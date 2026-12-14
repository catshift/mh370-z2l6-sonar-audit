"""Retrieve and audit public RADS corrected marine altimetry over the comparison area."""
from registration import ROOT,CACHE
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timedelta
from netCDF4 import Dataset
import pandas as pd,numpy as np,requests,hashlib,time
BASE='https://www.star.nesdis.noaa.gov/pub/sod/lsa/rads/data/'
DAY=datetime(2014,3,8)
EPOCH=(DAY-datetime(1985,1,1)).total_seconds()
# Coarse predictors near latitude 35.6S inferred from the first three pass tracks.
# Selection padded in longitude and time. Use actual per-sample metadata after download.
plans=[('j2',209,254,84.584,281.116,360*10/127,'2014-03-05T12:29:15',6745.85),
       ('j2',210,254,84.580,281.089,360*10/127,'2014-03-15T10:28:00',6745.85),
       ('sa',11,1002,8.794,158.935,360*35/501,'2014-02-27T05:53:00',35*86400/501),
       ('c2',51,782,4.289,164.098,24.854,'2014-02-24T07:31:25',5954.),
       ('c2',52,840,4.9,164.701,24.854,'2014-03-23T06:09:00',5954.)]
def choose(cycles=plans,lo=-1.,hi=16.1,pad=10):
    tasks=[]
    for sat,c,N,x1,x2,delta,t0,dt in cycles:
        day0=(datetime.fromisoformat(t0)-DAY).total_seconds()/86400.
        for i in range(1,N+1):
            t=day0+dt*.5*(i-1)/86400.
            x=((x1 if i%2 else x2)-delta*((i-1)//2))%360
            if lo<=t<=hi and abs(x-92)<=pad:
                code=f'{sat}p{i:04}c{c:03}'
                tasks.append(dict(sat=sat,cycle=c,number=i,track=code,est_x=x,est_day=t,url=BASE+f'{sat}/a/c{c:03}/{code}.nc'))
    return tasks
def fetch(a):
    p=CACHE/(a['track']+'.nc')
    if p.exists():return p
    for i in range(3):
        try:
            r=requests.get(a['url'],timeout=(16,95))
            if r.status_code==404:return None
            r.raise_for_status()
            assert r.content.startswith(b'CDF')
            p.write_bytes(r.content)
            return p
        except Exception as ex:
            print(a['track'],type(ex).__name__,flush=True)
            if i==2:return None
            time.sleep(4*(i+1))
def values(a,path,bounds=(87.5,-39.,96.5,-32.),start=-.5,stop=15+4/24+.5):
    with Dataset(path) as f:
        v=f.variables
        assert f.pass_number==a['number'] and f.cycle_number==a['cycle']
        assert 'seconds since 1985-01-01' in v['time'].units and v['ssha'].units=='m'
        def grab(k):
            if k not in v:return np.full(len(v['lat']),np.nan)
            return v[k][:].astype('d').filled(np.nan)
        day=(grab('time')-EPOCH)/86400
        lat=grab('lat');lon=grab('lon')%360
        idx=np.nanargmin(abs(lat+35.6))
        a.update(actual_lon=lon[idx],day=day[idx],size=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        h=grab('ssha')
        cl=grab('surface_class')
        flags=v['flags']
        bad=['continental_ice','alt_land','alt_non_ocean','alt_rain_or_ice','range_suspect','orbit_degraded']
        mask=sum(int(w)&65535 for w,name in zip(flags.flag_masks,flags.flag_meanings.split()) if name in bad)
        flag=grab('flags')
        failed=((np.nan_to_num(flag,nan=65535).astype('i4')&mask)!=0)
        assert v['surface_class'].flag_meanings.split()[0]=='open_ocean' and v['surface_class'].flag_values[0]==0
        w,s,e,n=bounds
        area=(day>=start)&(day<=stop)&(lon>=w)&(lon<=e)&(lat>=s)&(lat<=n)
        valid=(cl==0)&~failed&np.isfinite(h)&(np.abs(h)<1)
        window=(day>=(19*60+29)/86400)&(day<=15+4/24)
        a.update(area=area.sum(),usable=(area&window&valid).sum())
        q=pd.DataFrame(dict(day=day,lat=lat,lon=lon,ssh=h,water=cl==0,flags=flag,failed=failed,ok=valid,
                            window=window,raw_index=np.arange(len(day)),mle3=grab('ssha_mle3'),
                            wind=grab('wind_speed_alt'),wave=grab('swh_ku'),rms=grab('range_rms_ku')))
        q=q[area].copy();q['track']=a['track'];q['sat']=a['sat']
        return q
def main():
    tasks=choose()
    print('requested',len(tasks),pd.DataFrame(tasks).groupby('sat').size().to_dict(),flush=True)
    data=[]
    with ThreadPoolExecutor(3) as pool:
        for j,(a,p) in enumerate(zip(tasks,pool.map(fetch,tasks))):
            if p is None:print('missing',a['track'],flush=True);continue
            q=values(a,p)
            if len(q):data.append(q)
            if j%12==0:print(j,flush=True)
    s=pd.DataFrame(tasks)
    s.to_csv(ROOT/'radar_sources.csv',index=False,float_format='%.8f')
    print(s[s.usable>0][['track','day','est_x','actual_lon','area','usable']].round(3).to_string(index=False))
    q=pd.concat(data,ignore_index=True)
    q.to_csv(ROOT/'radar_obs.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    print(q.query('window and ok').groupby('sat').size())
if __name__=='__main__':main()
