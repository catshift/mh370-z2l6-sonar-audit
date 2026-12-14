"""Regional archive of upper-cell currents and dynamic height from multiple BRAN releases."""
from registration import ROOT,CACHE
from netCDF4 import Dataset,num2date
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timedelta
import numpy as np,pandas as pd,requests,hashlib,time,sys
BASE='https://thredds.nci.org.au/thredds/ncss/grid/gb6/BRAN/'
REL={'15':'BRAN_2015/OFAM','16':'BRAN_2016/OFAM','20':'BRAN2020/daily','23':'BRAN2023/daily','35':'BRAN3p5/OFAM'}
def source(ver,k):
    folder=REL[ver]
    u=BASE+f'{folder}/ocean_{k}_2014_03.nc?var={k}&horizStride=1&timeStride=1&north=-26&south=-44&west=83&east=103'
    if k!='eta_t':u+='&vertCoord=2.5'
    return u+'&time_start=2014-03-07T12:00:00Z&time_end=2014-03-31T12:00:00Z&accept=netcdf4'
def path(ver,k):
    return CACHE/f'bran{ver}-{k}.nc'
def get(arg):
    ver,k=arg
    u=source(ver,k)
    p=path(ver,k)
    if p.is_file():return True
    ts=time.time()
    for trial in range(3):
        try:
            r=requests.get(u,timeout=(45,360))
            if not r.ok:print(p.name,r.status_code,r.content[:180],flush=True)
            if r.status_code in (400,404):return False
            r.raise_for_status()
            assert r.content[:3] in (b'CDF',b'\x89HD')
            p.write_bytes(r.content)
            print(p.name,len(r.content),round(time.time()-ts,2),flush=True)
            return True
        except Exception as exc:
            print('error',p.name,exc,flush=True)
            if trial==2:return False
            time.sleep(5*(trial+1))
def check(ver,k):
    p=path(ver,k)
    with Dataset(p) as f:
        z=f.variables
        a=z[k]
        tvar=z[a.dimensions[0]]
        tv=num2date(tvar[:],tvar.units)
        print(ver,k,a.shape,str(tv[0]),str(tv[-1]),a.units,flush=True)
        assert tv[0].year==2014 and tv[0].month==3 and tv[0].day<=8
        return dict(release=ver,key=k,first=str(tv[0]),last=str(tv[-1]),nt=len(tv),nx=a.shape[-1],ny=a.shape[-2],
                    units=a.units,depth=z[a.dimensions[1]][0] if len(a.shape)==4 else None,missing=np.ma.getmaskarray(a[:]).sum(),
                    size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),url=source(ver,k))
def main():
    args=[(v,k) for v in sys.argv[1:] for k in (['u','v','eta_t'] if v!='20' else ['eta_t'])]
    with ThreadPoolExecutor(2) as pool:
        success=list(pool.map(get,args))
    data=[check(*a) for i,a in enumerate(args) if success[i]]
    if data:pd.DataFrame(data).to_csv(ROOT/('legacy_'+''.join(sys.argv[1:])+'.csv'),index=False)
if __name__=='__main__':main()
