"""Necessary surface displacement from BTO alone, conservative over continuous heights."""
from pathlib import Path
import sys
P62=Path(__file__).resolve().parent
sys.path.insert(0,str(P62.parent/'phase61'))
from inversion import *
import sat
from scipy.optimize import minimize_scalar
RMIN=6335.
SLANT=35000.
HT=[6.096,9.144,10.668,12.192]
FPM=.3048/60
RULES={'first':(co.T1,18400.,62.),'both':(co.T2,18395.,28.),'union':(co.T2,18395.,58.),
       'first2':(co.T1,18400.,124.),'both2':(co.T2,18395.,71.),'union2':(co.T2,18395.,101.)}
def bound(lon,lat,hlo,hhi,rule):
    # h is ellipsoidal altitude in km, surface speed is measured on the WGS84 ellipsoid.
    t,b0,allow=RULES[rule]
    x,y,Z=np.broadcast_arrays(lon,lat,.5*(hlo+hhi))
    half=(hhi-hlo)*.5
    assert np.all(hlo>=0) and np.all(hhi<=13.) and np.all(half>=0.)
    p,_,_,_,n=sat.frame(x,y,Z)
    s=sat.ephem(t)[0]
    assert np.linalg.norm(s)-sat.A-13.>SLANT
    assert sat.A*(1-sat.E)>RMIN
    line=sat.unit(s-p)
    base_cos=np.linalg.norm(np.cross(n,line),axis=-1)
    b=sat.link(t,x,y,Z,0.,0.)[0]
    need=np.maximum(0.,(np.abs(b-b0)-allow)*sat.C/2e6-half)
    ratio=1+hhi/RMIN
    start=np.minimum(1.,base_cos+half/SLANT)
    curve=1/RMIN+ratio/SLANT
    # Inverting need <= ratio * [s*start + .5*s^2*curve] at nonnegative s.
    d=2*(need/ratio)/(np.sqrt(start**2+2*curve*need/ratio)+start)
    return d
def caps(name,lon,lat):
    # 4 m height bins. Envelopes bound every intermediate height rather than sampling only at endpoints.
    edge=np.arange(3049)*.004
    upper=edge[1:];lower=edge[:-1]
    for rule,(t,b0,space) in RULES.items():
        required=bound(lon,lat,lower,upper,rule)
        for cap in HT:
            use=upper<=cap+1.e-10
            for kt in (430,500,550):
                speed=kt*1852/3600
                for scatter in (0.,2.,5.):
                    distance=np.maximum(required[use]-scatter,0.)
                    need_time=np.maximum(distance*1000/speed-(co.T2-t),0.)
                    vmax=1000*upper[use]/np.maximum(need_time,1.e-12)/FPM
                    peak=np.argmax(vmax)
                    row=dict(id=name,mode=rule,alt_km=cap,kt=kt,extra_km=scatter,d_min=distance.min(),
                        h_best=upper[peak],d_best=distance[peak],secs=need_time[peak],
                        fpm_limit=vmax[peak] if need_time[peak]>0 else np.inf)
                    for fpm in (7000,10000,13800,16000):
                        # Least additional displacement still needed, OR the largest slack if negative.
                        row['margin_'+str(fpm)]=np.min(distance-speed*((co.T2-t)*.001+upper[use]/(fpm*FPM)))
                    yield row
def direct(lon,lat,h,rule):
    t,b0,w=RULES[rule]
    actual=float(sat.link(t,lon,lat,h,0.,0.)[0])
    if abs(actual-b0)<=w:return 0.
    goal=b0+np.sign(actual-b0)*w
    def f(y):
        x=lon
        for k in range(6):
            v=float(sat.link(t,x,y,h,0.,0.)[0])-goal
            u=float(sat.link(t,x+.001,y,h,0.,0.)[0])-goal
            x-=.001*v/(u-v)
        assert abs(float(sat.link(t,x,y,h,0.,0.)[0])-goal)<1.e-5
        return G.inv(x,y,lon,lat)[2]/1000
    r=minimize_scalar(f,bounds=(lat-2.,lat+2.),method='bounded',options={'xatol':1e-9})
    return r.fun
def check(d):
    out=[]
    for q in d[d.id.isin(['X02','X03','X23','Q01','T1','T3','B0006'])].itertuples():
        for h in [0.,3.048,6.096,9.144,12.192]:
            for rule in ['first','both','union']:
                lb=bound(q.lon,q.lat,h,h,rule)
                actual=direct(q.lon,q.lat,h,rule)
                assert lb<=actual+.00001
                out.append(dict(id=q.id,alt=h,mode=rule,lower=lb,direct=actual,slack=actual-lb))
    t=pd.DataFrame(out)
    t.to_csv(P62/'geometry.csv',float_format='%.8f',index=False)
    print('geometry comparisons',len(t),t.slack.max(),flush=True)
    a=pd.read_csv(P61/'ends.csv.gz')
    a=a[(a.passed1>0)&(a.best<=1.)].copy()
    p=a.merge(d[['id','lon','lat']],on='id')
    flight=p.time*co.KTS*p.kt/1000.
    base=bound(p.lon.to_numpy(),p.lat.to_numpy(),p.h2.to_numpy(),p.h2.to_numpy(),'both')
    first=bound(p.lon.to_numpy(),p.lat.to_numpy(),p.alt.to_numpy(),p.alt.to_numpy(),'first')
    assert max(base-flight)<.002
    assert max(first-flight-p.kt*co.KTS*co.DURATION/1000)<.002
    p['need1']=first;p['need2']=base;p['sea_km']=flight
    p[['id','group','alt','h2','kt','time','need1','need2','sea_km']].to_csv(P62/'closure.csv',float_format='%.8f',index=False)
    print('reverse examples',len(p),'max excess',max(base-flight))
def run():
    d=subjects()
    out=[z for r in d.itertuples() for z in caps(r.id,r.lon,r.lat)]
    b=pd.DataFrame(out)
    b.to_csv(P62/'limits.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    q=b[(b.kt==500)&(b.extra_km==0)&(b.alt_km==12.192)]
    print(q[q['mode'].isin(['both','union','first','both2'])].pivot(index='id',columns='mode',values='fpm_limit').round(0).to_string())
    check(d)
if __name__=='__main__':run()
