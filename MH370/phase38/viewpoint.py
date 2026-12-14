"""Dated orbital geometry, not an attitude measurement. Calculate daylight opportunities for each scene."""
from orbits import *
import numpy as np, pandas as pd
import datetime as dt
from base64 import b32encode
from hashlib import sha1
import re
sys.path[:0]=[str(HERE.parent/'phase18'),str(HERE.parent/'phase7')]
import orbit as o
import registration as reg
from scipy.optimize import minimize_scalar,brentq
from functools import lru_cache
T0=dt.datetime(2014,3,23)
def records():
    for m,tag in enumerate(['20140331','20140402','20131209','20140620']):
        if '--offline' in sys.argv:
            u,v=(HERE/'phr1a.txt').read_text(encoding='ascii').splitlines()[2*m:2*m+2]
            assert u.startswith('1 38012U') and v.startswith('2 38012')
            o.verify_checksum(u,v)
            yield tag,o.Satrec.twoline2rv(u,v),u,v
            continue
        k='tle'+tag
        rec=next(h for h in a.js('way0')[1:] if h[1].startswith(tag))
        assert b32encode(sha1(a.get(k)).digest()).decode()==rec[5]
        q=a.read(k).splitlines()
        i=next(n for n,x in enumerate(q) if x.startswith('1 38012U'))
        assert 'PLEIADES 1A' in q[i-1] and q[i+1].startswith('2 38012')
        u,v=q[i:i+2]
        o.verify_checksum(u,v)
        yield tag,o.Satrec.twoline2rv(u,v),u,v
def solar(t,lon,lat):
    # NOAA fractional-year approximation. Local ENU unit vector and compass bearing, UTC.
    h=(t-T0).total_seconds()/3600.
    g=2*np.pi/365*(82-1+(h-12)/24)
    eq=229.18*(.000075+.001868*np.cos(g)-.032077*np.sin(g)-.014615*np.cos(2*g)-.040849*np.sin(2*g))
    dec=.006918-.399912*np.cos(g)+.070257*np.sin(g)-.006758*np.cos(2*g)+.000907*np.sin(2*g)-.002697*np.cos(3*g)+.00148*np.sin(3*g)
    hour=np.deg2rad(h*15+lon+eq/4-180)
    phi=np.deg2rad(lat)
    vec=np.array([-np.cos(dec)*np.sin(hour),
        np.cos(phi)*np.sin(dec)-np.sin(phi)*np.cos(dec)*np.cos(hour),
        np.sin(phi)*np.sin(dec)+np.cos(phi)*np.cos(dec)*np.cos(hour)])
    return vec,np.degrees(np.arctan2(vec[0],vec[1]))%360,np.degrees(np.arccos(vec[2]))
def sky(az,zen):
    z,t=np.radians([zen,az])
    return np.array([np.sin(z)*np.sin(t),np.sin(z)*np.cos(t),np.cos(z)])
def geometry(seconds,sat,lon,lat):
    ts=T0+dt.timedelta(seconds=float(seconds))
    p=o.ecef(lon,lat,0.)
    v=o.coord(ts,sat)[0]
    az,z=o.polar(p,v)
    off=180-o.polar(v,p)[1]
    sun,sa,sz=solar(ts,lon,lat)
    view=sky(az,z)
    normal=sun+view
    # From apparent top (the top's camera ray projected to sea level) to ground shadow.
    vec=view[:2]/view[2]-sun[:2]/sun[2]
    apparent=np.degrees(np.arctan2(*vec))%360
    tilt=np.degrees(np.arccos(normal[2]/np.linalg.norm(normal)))
    normal_az=np.degrees(np.arctan2(normal[0],normal[1]))%360
    return dict(time=ts.isoformat(timespec='milliseconds'),ut=seconds/3600,az=az,zen=z,off=off,
                sun=sa,elevation=90-sz,shadow=(sa+180)%360,specular_slope=tilt,normal_az=normal_az,
                range_km=np.linalg.norm(v-p),apparent_shadow=apparent,apparent_per_height=np.linalg.norm(vec))
def candidates(sat,lon,lat):
    p=o.ecef(lon,lat,0.)
    def distance(s):return np.linalg.norm(o.coord(T0+dt.timedelta(seconds=float(s)),sat)[0]-p)
    # Every time on the date, before filtering on daylight or off-nadir angle.
    t=np.arange(-240,86401+240,120)
    r=np.array([distance(v) for v in t])
    for i in np.flatnonzero((r[1:-1]<r[:-2])&(r[1:-1]<r[2:]))+1:
        if r[i]>3000:continue
        tm=minimize_scalar(distance,method='bounded',bounds=(t[i-1],t[i+1])).x
        if not 0<=tm<=86400:continue
        yield tm,geometry(tm,sat,lon,lat)
@lru_cache()
def scenes():
    return {i:reg.ll(q.centroid.x,q.centroid.y) for i,q in reg.patches().items()}
def run():
    records0=[];rows=[];brackets=[]
    for name,s,u,v in records():
        records0+=[u,v]
        for i,(x,y) in scenes().items():
            for t,h in candidates(s,x,y):
                q=dict(tle=name,scene=i,x=x,y=y,**h)
                rows.append(q)
                if h['elevation']<=0 or h['off']>=50:continue
                for limit in [25,30,35,40,45,47,50]:
                    def target(ts):return geometry(ts,s,x,y)['off']-limit
                    if target(t)>0:continue
                    t1=brentq(target,t-300,t)
                    t2=brentq(target,t,t+300)
                    snaps=[geometry(tt,s,x,y) for tt in np.linspace(t1,t2,61)]
                    g=dict(tle=name,scene=i,limit=limit,start=snaps[0]['time'],end=snaps[-1]['time'],span=t2-t1)
                    for k in ['sun','shadow','elevation','specular_slope','az','zen','apparent_shadow','apparent_per_height']:
                        values=np.array([z[k] for z in snaps])
                        if k in ['az','shadow','sun','apparent_shadow']:
                            values=h[k]+(values-h[k]+180)%360-180
                        g[k+'_lo']=min(values)
                        g[k+'_hi']=max(values)
                    brackets.append(g)
    if '--offline' not in sys.argv:(HERE/'phr1a.txt').write_text('\n'.join(records0)+'\n',encoding='ascii')
    t=pd.DataFrame(rows)
    t.to_csv(HERE/'passes.csv',index=False,float_format='%.9f')
    w=pd.DataFrame(brackets);w.to_csv(HERE/'bounds.csv',index=False,float_format='%.8f')
    print(t.query("scene==4 or (tle=='20140331' and elevation>0 and off<50)")[['tle','scene','time','off','elevation','az','sun','shadow','specular_slope']].round(2).to_string(index=False))
    if len(w):print(w.query("tle=='20140331' and limit==40")[['scene','start','end','shadow_lo','shadow_hi']].round(2).to_string(index=False))
if __name__=='__main__':run()
