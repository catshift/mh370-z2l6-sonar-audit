"""Acquire and verify public CAWCR and BRAN2020 subsets. NetCDF reads only on the main thread."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from calendar import monthrange
from datetime import date, timedelta
import time,sys,requests,netCDF4,numpy as np
HOME=Path(__file__).resolve().parent
CACHE=HOME/'.cache'
CACHE.mkdir(exist_ok=True)
WAVE='https://data-cbr.csiro.au/thredds/ncss/grid/catch_all/CMAR_CAWCR-Wave_archive/CAWCR_Wave_Hindcast_aggregate/gridded/ww3.glob_24m.'
OCEAN='https://thredds.nci.org.au/thredds/ncss/grid/gb6/BRAN/BRAN2020/daily/ocean_'
START=date(2014,3,8)
ENDS=[date(2015,7,31),date(2016,10,31)]
DAYS={'wave':6,'current':10}
def work(kind,begin=START,end=ENDS[-1]):
    start=begin
    while start<=end:
        stop=min(start+timedelta(days=DAYS[kind]-1),end,date(start.year,start.month,monthrange(start.year,start.month)[1]))
        for v in (['sea'] if kind=='wave' else ['u','v']):
            yield kind,start,stop,v
        start=stop+timedelta(days=1)
def link(job,box=None):
    kind,start,stop,v=job
    if kind=='wave':
        base=WAVE+f'{start:%Y%m}.nc?var=uuss,vuss,uwnd,vwnd&horizStride=2&timeStride=6'
    else:
        base=OCEAN+f'{v}_{start:%Y_%m}.nc?var={v}&horizStride=3&vertCoord=2.5&timeStride=1'
    h0,h1=('00','23') if kind=='wave' else ('12','12')
    west,south,east,north=box or (29,-50,120,-3)
    if box:base=base.replace('horizStride=2','horizStride=1').replace('horizStride=3','horizStride=1')
    return base+f'&north={north}&south={south}&west={west}&east={east}&time_start={start}T{h0}:00:00Z&time_end={stop}T{h1}:00:00Z&accept=netcdf4'
def name(job,folder=CACHE):
    kind,start,stop,v=job
    return folder/f'{v}-{start}-{stop}.nc'
def fetch(job,folder=CACHE,box=None):
    path=name(job,folder)
    if path.is_file():return path
    for k in range(5):
        try:
            t=time.time()
            r=requests.get(link(job,box),timeout=(35,270))
            r.raise_for_status()
            assert r.content.startswith(b'\x89HDF') and len(r.content)>(9000 if box else 80000)
            path.write_bytes(r.content)
            print(path.name,len(r.content),round(time.time()-t,2),flush=True)
            return path
        except Exception as ex:
            print('retry',path.name,k,type(ex).__name__,flush=True)
            if k==4:return None
            time.sleep((k+1)*4)
def inspect(job,folder=CACHE):
    kind,start,stop,v=job
    with netCDF4.Dataset(name(job,folder)) as a:
        vars=a.variables
        issea=kind=='wave'
        t,y,x=[np.array(vars[k][:],dtype=float) for k in (('time','latitude','longitude') if issea else ('Time','yu_ocean','xu_ocean'))]
        t-=(8832 if issea else 12850)
        t0=(start-START).days
        assert np.allclose(t,np.arange(t0,t0+(stop-start).days+1,.25 if issea else 1)+(0 if issea else .5),atol=.001)
        values={}
        for k in (['uuss','vuss','uwnd','vwnd'] if issea else [v]):
            arr=vars[k]
            if not issea and arr.dtype=='float32':
                arr.set_auto_maskandscale(False)
                a0=arr[:].reshape(len(t),len(y),len(x))/3.051851e-4
                assert np.nanmax(abs(a0))<32768 and np.nanmax(abs(a0-np.rint(a0)))<.002
                values[k]=np.where(np.isfinite(a0),np.rint(a0),-32768).astype('i2')
                continue
            assert np.isclose(arr.scale_factor,{'uuss':.0005,'vuss':.0005,'uwnd':.1,'vwnd':.1,'u':.0003051851,'v':.0003051851}[k])
            assert float(arr.add_offset)==0
            arr.set_auto_maskandscale(False)
            a0=arr[:].reshape(len(t),len(y),len(x))
            assert np.all((np.abs(a0.astype('i4'))<20000)|(a0==arr._FillValue))
            values[k]=a0
        if not issea:assert vars['st_ocean'][0]==2.5
    return t,y,x,values
def store(kind,jobs,tag,folder=CACHE):
    allvars={}
    for job in jobs:
        t,y,x,vals=inspect(job,folder)
        if not allvars:x0,y0=x,y
        assert np.allclose(x,x0) and np.allclose(y,y0)
        for k,a in vals.items():allvars.setdefault(k,[]).append((t,a))
    results={}
    for i,(k,segments) in enumerate(allvars.items()):
        t=np.concatenate([s[0] for s in segments])
        a=np.concatenate([s[1] for s in segments])
        if i==0:t0=t
        assert np.allclose(t,t0) and np.allclose(np.diff(t),.25 if kind=='wave' else 1)
        assert (a==-32767 if kind=='wave' else a==-32768).mean()<.45
        results[k]=a
    print(kind,tag,t0[[0,-1]],y0[[0,-1]],x0[[0,-1]],a.shape,flush=True)
    np.savez_compressed(CACHE/f'{kind}-{tag}.npz',t=t0,y=y0,x=x0,**results)
def run(kind,workers=3):
    start=START
    for i,end in enumerate(ENDS):
        jobs=list(work(kind,start,end))
        with ThreadPoolExecutor(workers) as pool:paths=list(pool.map(fetch,jobs))
        missing=[]
        for job,p in zip(jobs,paths):
            try:inspect(job)
            except Exception as e:print(job,type(e).__name__,str(e)[:95]);missing.append(job)
        print('unavailable',len(missing),flush=True)
        if not missing:store(kind,jobs,i)
        start=end+timedelta(days=1)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 3)
