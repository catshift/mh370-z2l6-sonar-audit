"""Contemporaneous public IAU CPS SatChecker archival elements. No modern orbit extrapolation."""
from other import *
from functools import lru_cache
from pyproj import Transformer
import numpy as np,datetime as dt
sys.path.insert(0,str(HERE.parent/'phase18'/'.cache'/'pkg'))
from sgp4.api import Satrec,jday
from sgp4.io import verify_checksum
from sgp4.propagation import gstime
from sgp4.conveniences import sat_epoch_datetime
G2C=Transformer.from_crs(4979,4978,always_xy=True)
NAMES={37840:'V1',38047:'V2',33063:'FM39',37849:'NPP',38012:'PHR1A'}
@lru_cache(None)
def records(k):
    r=a.js(k)
    z=[]
    for b in r['data']:
        l1=b['tle_line1'].rstrip('\\');l2=b['tle_line2'].strip()
        assert len(l1)==len(l2)==69 and b['data_source'] in ['spacetrack','celestrak']
        verify_checksum(l1,l2)
        s=Satrec.twoline2rv(l1,l2)
        assert int(b['satellite_id'])==s.satnum
        epoch=pd.Timestamp(sat_epoch_datetime(s)).tz_convert(None)
        assert abs((epoch-pd.Timestamp(b['epoch']).tz_convert(None)).total_seconds())<=1.1
        z.append((epoch,l1,l2,s))
    assert len(z)==r['count'] and len(z)
    return sorted(z,key=lambda v:v[0])
def nearest(n,t,prefix='iau'):
    z=records(prefix+str(n))
    return min(z,key=lambda v:abs((v[0]-t).total_seconds()))
def fixed(e,t,shift):
    s=e[-1]
    shifts=np.atleast_1d(shift).astype('float64')
    d,f=jday(t.year,t.month,t.day,t.hour,t.minute,t.second+t.microsecond*1e-6)
    dd=f+shifts/86400
    err,z,_=s.sgp4_array(d+np.floor(dd),dd-np.floor(dd))
    assert (err==0).all()
    theta=gstime(d+f)+7.2921158553e-5*shifts
    x,y,h=z.T
    ct=np.cos(theta);st=np.sin(theta)
    return np.column_stack([ct*x+st*y,-st*x+ct*y,h])
def observation(n,t,shifts,x,y,prefix='iau'):
    el=nearest(n,t,prefix)
    pos=fixed(el,t,shifts)
    rx=np.array(G2C.transform(x,y,0.))/1000
    a0,b0=np.deg2rad([x,y])
    up=np.array([np.cos(a0)*np.cos(b0),np.sin(a0)*np.cos(b0),np.sin(b0)])
    diff=pos-rx
    rng=np.linalg.norm(diff,axis=1)
    elev=np.rad2deg(np.arcsin((diff@up)/rng))
    return elev,rng,el[0]
def sanity():
    t=pd.Timestamp('2014-03-07 18:55:37.18')
    lines=(HERE.parent/'phase18'/'orbit_elements.txt').read_text().splitlines()
    z=records('iau37849')
    checks=[]
    for e in z:
        hit=e[1] in lines
        if hit: assert list(map(float,e[2].split()))==list(map(float,lines[lines.index(e[1])+1].split()))
        checks.append(dict(epoch=e[0],same=hit,other_lines=len(lines)//2))
    print('NPP duplicate epochs',sum(q['same'] for q in checks),'of',len(checks))
    pd.DataFrame(checks).to_csv(HERE/'npp.csv',index=False)
    e=nearest(37849,t)
    # Cross-check 18:55:37.18 geometry against the separate NOAA/UMD series
    dt1=[]
    for x,y in zip(lines[::2],lines[1::2]):
        s=Satrec.twoline2rv(x,y)
        dt1.append((pd.Timestamp(sat_epoch_datetime(s)).tz_convert(None),x,y,s))
    other=min(dt1,key=lambda v:abs((v[0]-t).total_seconds()))
    print(e[0],other[0],np.linalg.norm(fixed(e,t,0)-fixed(other,t,0)))
if __name__=='__main__':sanity()
