"""IMOS GHRSST 1-day daytime & night-time skin temperatures on 0.02 degree pixels. No L4 interpolation."""
from registration import CACHE,ROOT
from netCDF4 import Dataset,num2date
import requests,hashlib
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timedelta
import numpy as np,pandas as pd,sys,time
BASE='https://imos-data.s3.ap-southeast-2.amazonaws.com/IMOS/SRS/SST/ghrsst/L3S-1d/'
DIR=CACHE/'sst'
DIR.mkdir(exist_ok=True)
def address(job):
    w,d=job
    code='032000' if w=='day' else '152000'
    which='day' if w=='day' else 'night'
    return BASE+f'{w}/2014/201403{d:02}{code}-ABOM-L3S_GHRSST-SSTskin-AVHRR_D-1d_{which}.nc'
def fetch(job):
    w,d=job
    file=DIR/f'{w}{d}.nc'
    if not file.exists():
        for i in range(4):
            try:
                response=requests.get(address(job),timeout=(20,130))
                response.raise_for_status()
                data=response.content
                assert data[:4]==b'\x89HDF'
                file.write_bytes(data)
                break
            except Exception as ex:
                print(job,i,type(ex).__name__,flush=True)
                if i==3:return None
                time.sleep(5*i+1)
    return file
def decode(job,file):
    w,d=job
    with Dataset(file) as f:
        v=f.variables
        ix=v['lon'][:];iy=v['lat'][:]
        xx=np.where((ix>=85)&(ix<=100))[0];yy=np.where((iy<=-29)&(iy>=-41))[0]
        ii=np.s_[xx.min():xx.max()+1];jj=np.s_[yy.min():yy.max()+1]
        x=np.array(ix[ii],float);y=np.array(iy[jj],float)[::-1]
        assert (len(x),len(y))==(750,600)
        t=v['time']
        stamp=num2date(int(t[0]),t.units)
        assert stamp.day==d and stamp.month==3 and stamp.year==2014
        origin=(d-8)+(stamp.hour*60+stamp.minute)/1440
        def sub(k):
            return v[k][0,jj,ii].astype('f').filled(np.nan)[::-1]
        q=sub('quality_level')
        s=sub('sea_surface_temperature')-273.15
        u=sub('sses_bias')
        time0=origin+sub('sst_dtime')/86400
        j=(q>=4)&np.isfinite(s)&np.isfinite(time0)
        assert np.all((s[j]>-2)&(s[j]<35))
        np.savez_compressed(file.with_suffix('.npz'),x=x,y=y,s=s,q=q,bias=u,t=time0)
        x0,y0=np.meshgrid(x,y)
        area=(x0>=89)&(x0<=95)&(y0>=-37.5)&(y0<=-33)
        b=j&area
        avg=np.median(time0[b]) if b.any() else np.nan
        return dict(source=w,day=d,ref_time=str(stamp),version=f.product_version,coverage=b.sum()/area.sum(),
            best=(b&(q==5)).sum()/area.sum(),utc_offset_h=(avg-(d-8))*24,nt=b.sum(),
            first=f.time_coverage_start,end=f.time_coverage_end,size=file.stat().st_size,sha256=hashlib.sha256(file.read_bytes()).hexdigest(),url=address(job))
def grab():
    tasks=[(w,j) for w in ['day','ngt'] for j in range(8,24)]
    records=[]
    with ThreadPoolExecutor(3) as pool:
        for job,file in zip(tasks,pool.map(fetch,tasks)):
            if not file:continue
            r=decode(job,file);records.append(r)
            print(job,r['nt'],round(r['coverage'],4),round(r['utc_offset_h'],2),flush=True)
            pd.DataFrame(records).to_csv(CACHE/'skin.csv',index=False,float_format='%.7f')
    assert len(records)==32
    pd.DataFrame(records).to_csv(ROOT/'skin_sources.csv',index=False,float_format='%.7f')
if __name__=='__main__':
    if 'first' in sys.argv:print(decode(('day',11),DIR/'day11.nc'))
    else:grab()
