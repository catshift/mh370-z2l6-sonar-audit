"""Get public HYCOM GOFS 3.0 analysis and GOFS 3.1 reanalysis currents on their native time axis."""
from registration import CACHE,ROOT
from datetime import datetime,timedelta
from netCDF4 import Dataset,num2date
from pathlib import Path
import pandas as pd,numpy as np,time,requests,hashlib,sys
urlnames={"53":"https://ncss.hycom.org/thredds/ncss/grid/GLBv0.08/expt_53.X/data/2014","91":"https://ncss.hycom.org/thredds/ncss/grid/GLBu0.08/expt_91.0/uv3z"}
def jobs(k):
    first=datetime(2014,3,8)
    d=24 if k=='91' else 4
    step=24 if k=='91' else 3
    for j in range(0,24,d):
        a=first+timedelta(days=j);b=a+timedelta(hours=d*24-step)
        url=(urlnames[k]+f'?var=water_u,water_v&north=-26&south=-44&west=83&east=103&vertCoord=0&horizStride=1'
              +f'&time_start={a:%Y-%m-%dT%H}:00:00Z&time_end={b:%Y-%m-%dT%H}:00:00Z&timeStride=1&accept=netcdf4')
        yield url,CACHE/f'hy{k}-{j:02}.nc',a,b,step
def get(k):
    rows=[]
    for u,p,a,b,dt in jobs(k):
        if not p.exists():
            for j in range(3):
                try:
                    r=requests.get(u,timeout=(30,245))
                    if not r.ok:print(r.status_code,r.content[:210],flush=True)
                    r.raise_for_status()
                    assert r.content[:3] in (b'CDF',b'\x89HD'),r.content[:80]
                    p.write_bytes(r.content);break
                except Exception as err:
                    print('failed',type(err).__name__,p.name,flush=True)
                    if j==2:raise
                    time.sleep(8+10*j)
        with Dataset(p) as f:
            v=f.variables
            t=num2date(v['time'][:],v['time'].units)
            print(p.name,len(t),str(t[0]),str(t[-1]),v['water_u'].shape,flush=True)
            actual=[str(q) for q in t]
            expected=[str(a+timedelta(hours=h)) for h in range(0,int((b-a).total_seconds()/3600)+dt,dt)]
            missing=[q for q in expected if q not in actual]
            allowed=[str(datetime(2014,3,8)+timedelta(hours=h)) for h in (60,201,372)] if k=='53' else []
            assert missing==[q for q in allowed if q in expected]
            assert actual==[q for q in expected if q not in missing]
            assert str(t[-1])==str(b) and float(v['depth'][0])==0
            assert v['water_u'].shape==v['water_v'].shape
            rows.append(dict(model=k,begin=str(t[0]),end=str(t[-1]),step=dt,nt=len(t),nx=len(v['lon']),ny=len(v['lat']),
                        skipped_hours=' '.join(str(q).replace(' ','T') for q in missing),
                        bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),url=u))
    pd.DataFrame(rows).to_csv(ROOT/f'hy{k}_sources.csv',index=False)
if __name__=='__main__':
    for k in (sys.argv[1:] or ['91','53']):get(k)
