"""Get 54-day matched currents from three other BRAN releases, and two IMOS products."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'phase7'))
sys.path.insert(0,str(ROOT.parent/'phase5'))
from legacy import BASE,REL
import imos,fields
from subsets import CACHE,link,START
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timedelta,date
from netCDF4 import Dataset,num2date
import numpy as np,pandas as pd,requests,time,hashlib
from scipy.ndimage import distance_transform_edt
OUT=ROOT/'.cache'/'extra';OUT.mkdir(exist_ok=True)
BOX=(68.,-49.6,118.4,-10.4)
def jobs(ver):
    for start,stop in [(START,date(2014,3,31)),(date(2014,4,1),date(2014,4,30))]:
        for v in ['u','v']:
            url=link(('current',start,stop,v),BOX).replace(REL['20'],REL[ver])
            yield OUT/f'{ver}-{v}-{start.month}.nc',url
def download(arg):
    p,url=arg
    if p.is_file():return
    for k in range(4):
        try:
            t=time.time();r=requests.get(url,timeout=(30,240));r.raise_for_status()
            assert r.content[:3] in (b'CDF',b'\x89HD')
            p.write_bytes(r.content)
            print(p.name,len(r.content),round(time.time()-t,1),flush=True)
            return
        except Exception as e:
            print('failed',p.name,str(e)[:180],flush=True)
            if k==3:raise
            time.sleep(5*(k+1))
def save(ver,t,y,x,ab):
    assert np.allclose(np.diff(t),1) and t[0]<=.51 and t[-1]>=52.
    assert np.all(np.diff(y)>0) and np.all(np.diff(x)>0)
    assert np.nanmax(abs(ab))<5
    z=np.where(np.isfinite(ab),np.rint(ab/3.051851e-4),-32768).astype('i2')
    tag='sar'+ver
    np.savez_compressed(CACHE/f'current-{tag}.npz',t=t,y=y,x=x,u=z[:,:,:,0],v=z[:,:,:,1])
    return fields.prepare('current',tag)
def record(p,url):
    return dict(name=p.name,size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),url=url)
def readbran(ver):
    rec=[];b={'u':[],'v':[]}
    for p,u in jobs(ver):
        rec.append(record(p,u))
        k=p.name.split('-')[1]
        with Dataset(p) as f:
            a=f[k];dt,dz,dy,dx=a.dimensions
            assert abs(f[dz][0]-2.5)<.01
            v=a[:,0].astype('f').filled(np.nan)
            z=num2date(f[dt][:],f[dt].units)
            t=np.array([(datetime(o.year,o.month,o.day,o.hour,o.minute,o.second)-imos.T0).total_seconds()/86400 for o in z])
            x=f[dx][:].filled(np.nan);y=f[dy][:].filled(np.nan)
            if len(rec)>1:assert np.allclose(x,x0) and np.allclose(y,y0)
            x0,y0=x,y
            b[k].append((v,t))
    t,tv=[np.concatenate([r[1] for r in b[k]]) for k in ['u','v']]
    assert np.allclose(t,tv)
    v=np.stack([np.concatenate([r[0] for r in b[k]]) for k in ['u','v']],axis=-1)
    return rec,save('B'+ver,t,y,x,v)
def readimos(mode):
    items=[(mode,i) for i in range(55)]
    with ThreadPoolExecutor(2) as p:list(p.map(imos.get,items))
    rows=[];data=[]
    for arg in items:
        path=imos.nc(*arg);rows.append(record(path,imos.url(*arg)))
        with Dataset(path) as f:
            y=f['LATITUDE'][:].filled(np.nan);x=f['LONGITUDE'][:].filled(np.nan)
            t=num2date(f['TIME'][0],f['TIME'].units)
            assert str(t)[:19]==str(imos.T0+timedelta(days=arg[1]))
            ix=(x>=68)&(x<=118.4);iy=(y>=-49.6)&(y<=-10.4)
            cur=[]
            for k in ('UCUR','VCUR'):
                a=f[k][0,iy,ix].astype('f')
                cur.append(a.filled(0. if getattr(f[k],'_FillValue',None)==0. else np.nan))
            data.append(np.stack(cur,axis=-1))
    a=np.stack(data)
    # DM has individual components flagged missing when exactly zero.
    # Preserve zeros except where both components vanish for the whole time period.
    dry=(np.isnan(a)|(a==0)).all(axis=(0,3))
    a[:,dry,:]=np.nan
    for j in range(len(a)):
        bad=(~np.isfinite(a[j])).any(-1)
        if (bad!=dry).any():
            ii=distance_transform_edt(bad,return_distances=False,return_indices=True)
            d=bad&~dry
            a[j,d,:]=a[j,ii[0][d],ii[1][d],:]
    return rows,save(mode,np.arange(len(items),dtype='d'),y[iy],x[ix],a)
def main(args):
    for arg in args:
        if arg in ('NRT','DM'):rows,info=readimos(arg)
        else:
            with ThreadPoolExecutor(2) as pool:list(pool.map(download,jobs(arg)))
            rows,info=readbran(arg)
        pd.DataFrame(rows).to_csv(ROOT/f'sources_{arg}.csv',index=False)
        pd.DataFrame(info).to_csv(ROOT/f'field_checks_{arg}.csv',index=False)
if __name__=='__main__':main(sys.argv[1:] or ['NRT','DM','15','16','23'])
