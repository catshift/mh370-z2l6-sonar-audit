"""Independent SNPP pointing check. TEME to pseudo-ECEF, no polar wobble or light time."""
from scene import *
import datetime as dt
import math
from pyproj import Transformer
from scipy.optimize import minimize_scalar,brentq
sys.path.insert(0,str(CACHE/'pkg'))
from sgp4.api import Satrec, jday
from sgp4.propagation import gstime
from sgp4.io import verify_checksum

TLE=CACHE/'NPP_historical_tle.txt'
SUBSET=HOME/'orbit_elements.txt'
G2C=Transformer.from_crs(4979,4978,always_xy=True)
C2G=Transformer.from_crs(4978,4979,always_xy=True)
L0=(94.12879,5.36613)
L1=(94.21238,5.35385)
EPOCH={2:dt.datetime(2014,3,2,20,28,2),6:dt.datetime(2014,3,6,19,10,8),7:dt.datetime(2014,3,7,18,55,37,180000)}
A1=((109+23.7/60,16+50/60),(112+14.7/60,18+39.7/60))
def subset():
    q=TLE.read_text().splitlines()
    rows=[]
    for a,b in zip(q,q[1:]):
        if a.startswith('1 37849') and b.startswith('2 37849') and '14057.'<=a[18:24]<='14072.':
            verify_checksum(a,b)
            if a not in rows:rows+=[a,b]
    SUBSET.write_text('\n'.join(rows)+'\n',encoding='ascii')
@lru_cache(None)
def elements():
    a=SUBSET.read_text().splitlines()
    return [(float(s[18:32]),Satrec.twoline2rv(s,r)) for s,r in zip(a[::2],a[1::2])]
def ordinal(date):
    return 14001+(date-dt.datetime(2014,1,1)).total_seconds()/86400
def coord(date,sat,dut1=0.):
    j,f=jday(date.year,date.month,date.day,date.hour,date.minute,date.second+date.microsecond*1.e-6)
    err,v,w=sat.sgp4(j,f)
    assert err==0
    theta=gstime(j+f+dut1/86400.)
    c=math.cos(theta);s=math.sin(theta)
    r=np.array([[c,s,0],[-s,c,0],[0,0,1.]])
    return r@v,r@w
def ecef(x,y,h):
    return np.array(G2C.transform(x,y,h*1000))*.001
def geo(v):
    x,y,h=C2G.transform(*(v*1000))
    return x,y,h*.001
def polar(obs,tar):
    x,y=np.deg2rad(geo(obs)[:2])
    east=np.array([-np.sin(x),np.cos(x),0.])
    up=np.array([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)])
    north=np.cross(up,east)
    ray=(tar-obs)/np.linalg.norm(tar-obs)
    return np.rad2deg(np.arctan2(ray@east,ray@north))%360,np.rad2deg(np.arccos(np.clip(ray@up,-1,1)))
def point(base,sat,h):
    u=ecef(*base,0.)
    v=sat-u
    w=brentq(lambda z:geo(u+z*v)[2]-h,-.001,.12,xtol=1.e-13)
    a=geo(u+w*v)
    return a[:2]
def line_dist(x,y,line=A1):
    a,b=line
    az,_,s=G.inv(*a,*b)
    def f(d):
        return geod(*G.fwd(*a,az,d)[:2],x,y)
    m=minimize_scalar(f,bounds=(0,s),method='bounded')
    lon,lat,rev=G.fwd(*a,az,m.x)
    return dict(cross_km=m.fun,along_km=m.x*.001,near_x=lon,near_y=lat,bearing=(rev+180.)%360)
def check():
    if TLE.exists():subset()
    rows=[]
    src=pd.read_csv(HOME/'positives.csv')
    for r in src.query('inner==3').itertuples():
        k=int(r.id[11:13])
        when=EPOCH[k]
        base=L0 if k==7 else (r.x,r.y)
        for epoch,sat in sorted(elements(),key=lambda t:abs(t[0]-ordinal(when)))[:3]:
            for dt_s,dut in [(0.,0.),(-2.,0.),(2.,0.),(0.,-.5),(0.,.5)]:
                t=when+dt.timedelta(seconds=dt_s)
                v,_=coord(t,sat,dut)
                sx,sy,sh=geo(v)
                obs=ecef(*base,0.)
                bearing,z=polar(obs,v)
                look=180.-polar(v,obs)[1]
                for alt in (0.,9.144,10.668,11.186,11.2776,11.5824,11.8872,12.3636,13.):
                    x,y=point(base,v,alt)
                    dist=geod(*base,x,y)
                    checks={}
                    if k==7:checks['error_reported_km']=geod(*L1,x,y)
                    if k==6:checks.update(line_dist(x,y))
                    rows.append(dict(day=k,time=when.isoformat(),offset_s=dt_s,dut1=dut,tle=epoch,
                            lag_h=24*(ordinal(when)-epoch),sample=r.sample,lon=base[0],lat=base[1],sat_x=sx,sat_y=sy,sat_km=sh,
                            satellite_look=look,zenith=z,bearing_los=bearing,alt_km=alt,x=x,y=y,dist=dist,**checks))
    d=pd.DataFrame(rows)
    store_csv(d,'look.csv','%.10f')
    print(d.query('offset_s==0 and dut1==0 and alt_km==11.5824').round(5).to_string(index=False))
if __name__=='__main__':check()
