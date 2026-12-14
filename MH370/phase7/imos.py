"""Fetch IMOS altimetry, both original near-real-time and delayed mode, and verify metadata."""
from registration import ROOT,CACHE
from datetime import datetime,timedelta
from netCDF4 import Dataset,num2date
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd, requests,hashlib,time
FOLDER=CACHE/'imos'
FOLDER.mkdir(exist_ok=True)
SOURCE='https://imos-data.s3.ap-southeast-2.amazonaws.com/IMOS/OceanCurrent/GSLA/'
T0=datetime(2014,3,8)
def url(mode,day):
    tail={'DM':'DM03','NRT':'NRT'}[mode]
    return SOURCE+f'{mode}/2014/IMOS_OceanCurrent_HV_{T0+timedelta(days=day):%Y%m%d}T000000Z_GSLA_FV02_{tail}.nc'
def nc(mode,day):
    return FOLDER/f'{mode}_{day}.nc'
def get(p):
    path=nc(*p)
    if path.exists():return
    for j in range(4):
        try:
            r=requests.get(url(*p),timeout=(12,70))
            r.raise_for_status()
            buf=r.content
            assert buf[:3] in (b'CDF',b'\x89HD')
            path.write_bytes(buf)
            return
        except Exception as err:
            print('retry',p,err,flush=True)
            if j==3:raise
            time.sleep(2*(j+1))
def check(mode,day):
    path=nc(mode,day)
    with Dataset(path) as f:
        v=f.variables
        t=num2date(v['TIME'][0],v['TIME'].units)
        assert str(t)[:19]==str(T0+timedelta(days=day))
        x=v['LONGITUDE'][:].filled(np.nan);y=v['LATITUDE'][:].filled(np.nan)
        out=dict(mode=mode,day=day,code=getattr(f,'product_type',''),created=getattr(f,'date_created',''),date=str(t)[:10],
                 nx=len(x),ny=len(y),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),url=url(mode,day))
        j=(x>=78)&(x<=107);i=(y>=-46)&(y<=-25)
        assert all(np.diff(x)>0) and all(np.diff(y)>0)
        for k,d in [('UCUR','eastward'),('VCUR','northward')]:
            assert d in v[k].standard_name and v[k].units in ('m/s','m s-1')
            w=v[k][0,i,j]
            out[k+'_max_abs']=np.nanmax(abs(w))
            out[k+'_missing']=np.ma.getmaskarray(w).sum()
        return out
def fetch():
    items=[(m,d) for m in ('NRT','DM') for d in range(-1,25)]
    with ThreadPoolExecutor(3) as pool:
        for j,_ in enumerate(pool.map(get,items)):
            if j%10==0:print(j,flush=True)
    s=pd.DataFrame([check(*p) for p in items])
    print(s.groupby('mode').agg(n=('day','size'),types=('code','nunique'),max_u=('UCUR_max_abs','max'),max_miss=('UCUR_missing','max')))
    s.to_csv(ROOT/'imos_sources.csv',index=False,float_format='%.7f')
if __name__=='__main__':fetch()
