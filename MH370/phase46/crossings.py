"""Unsteered nearest-pass geometry with actual time-varying targets. A necessary condition only."""
from windows import *
from scipy.optimize import minimize_scalar
sys.path.insert(0,str(HERE46.parent/'phase8'))
import sat
T0=pd.Timestamp("2014-03-07 18:00")
TLIGHT=pd.Timestamp("2014-03-07 18:55:37.180")
TARC=pd.Timestamp("2014-03-08 00:19:29.416")
def arc_lon(s):
    t=(TARC-T0).total_seconds()
    x=np.full_like(s,95.,dtype='float64')
    def b(lon):return sat.link(t,lon,-s,6.096,0.,0.)[0]-18400.
    for j in range(8):
        v=b(x)
        x-=.01*v/(b(x+.01)-v)
    assert max(abs(b(x)))<.0001
    return x
def sites():
    q=pd.read_csv(HERE46.parent/'phase18'/'positives.csv').query("inner==3")
    for r,t in zip(q.itertuples(),[pd.Timestamp('2014-03-02 20:28:02'),pd.Timestamp('2014-03-06 19:10:08'),TLIGHT]):
        yield f'light{t.day}',t,r.x,r.y
    ss=np.arange(20.,40.001,.25)
    for s,x in zip(ss,arc_lon(ss)):yield 'arc',TARC,x,-s
def geometry(z,x,y,height=0.):
    x,y,h=np.broadcast_arrays(x,y,height)
    g=np.stack(G2C.transform(x,y,h*1000.),axis=-1)/1000
    v=z-g
    dist=np.linalg.norm(v,axis=-1)
    up=np.stack([np.cos(np.radians(x))*np.cos(np.radians(y)),np.sin(np.radians(x))*np.cos(np.radians(y)),np.sin(np.radians(y))],axis=-1)
    elev=np.degrees(np.arcsin(np.clip(np.sum(v*up,axis=-1)/dist,-1,1)))
    off=np.degrees(np.arccos(np.clip(np.sum(v*z,axis=-1)/dist/np.linalg.norm(z,axis=-1),-1,1)))
    return dist,off,elev
def minima(d):
    return np.flatnonzero((d[1:-1]<d[:-2])&(d[1:-1]<d[2:]))+1
def make(r,t,span):
    sec=np.arange(-span-30,span+31,20)
    e=nearest(r.norad,t)
    z=fixed(e,t,sec)
    return sec,e,z
def point_passes(r,cache,name,t,x,y):
    if t not in cache:cache[t]=make(r,t,5400)
    sec,e,z=cache[t]
    dist,off,elev=geometry(z,x,y)
    for i in minima(dist):
        if elev[i]<-1:continue
        def fun(s):return geometry(fixed(e,t,s),x,y)[0][0]
        offset=minimize_scalar(fun,method='bounded',bounds=(sec[i-1],sec[i+1])).x
        if abs(offset)>5400:continue
        d,f,a=geometry(fixed(e,t,offset),x,y)
        if a[0]<0:continue
        yield dict(norad=r.norad,sensor=r.name,group=r.group,target=name,x=x,y=y,ref=t,epoch=e[0],dt=offset,utc=t+pd.Timedelta(seconds=offset),range=d[0],off=f[0],elev=a[0])
def dynamic(r,scenario,p):
    p=p.sort_values('seconds').drop_duplicates('seconds')
    lo=p.seconds.min();hi=p.seconds.max()
    t=T0+pd.Timedelta(seconds=(lo+hi)/2)
    e=nearest(r.norad,t)
    def calc(s):
        s=np.atleast_1d(s)
        z=fixed(e,T0,s)
        x=np.interp(s,p.seconds,p.lon);y=np.interp(s,p.seconds,p.lat)
        h=np.interp(s,p.seconds,p.fl)*.03048
        return (*geometry(z,x,y,h),x,y)
    sec=np.arange(lo,hi,10.)
    for k in minima(calc(sec)[0]):
        off=minimize_scalar(lambda v:calc(v)[0][0],method='bounded',bounds=(sec[k-1],sec[k+1])).x
        d,f,a,x,y=(v[0] for v in calc(off))
        if a<=0:continue
        yield dict(norad=r.norad,sensor=r.name,group=r.group,scenario=scenario,x=x,y=y,epoch=e[0],seconds=off,utc=T0+pd.Timedelta(seconds=off),range=d,off=f,elev=a)
def scope():
    sensors=pd.read_csv(HERE46/'sensors.csv').query("n>0")
    paths=pd.read_csv(HERE46.parent/'phase30'/'pair_paths.csv.gz')
    stat=[];moving=[]
    for r in sensors.itertuples():
        cache={}
        for name,t,x,y in sites():stat.extend(point_passes(r,cache,name,t,x,y))
        for k,g in paths.groupby('scenario'):moving.extend(dynamic(r,k,g))
    t=pd.DataFrame(stat);u=pd.DataFrame(moving)
    t.to_csv(HERE46/'passes.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.8f')
    u.to_csv(HERE46/'moving.csv',index=False,float_format='%.8f')
    q=t.query("target=='arc' and off<=57 and abs(dt)<=3600").sort_values('dt')
    w=q.groupby(['sensor','group']).agg(t0=('utc','min'),t1=('utc','max'),min_lat=('y','min'),max_lat=('y','max'),min_angle=('off','min'),max_angle=('off','max')).sort_values('t0')
    w.to_csv(HERE46/'arc_windows.csv',float_format='%.7f')
    print(w[['t0','min_lat','max_lat','min_angle']].round({'min_angle':1}).to_string()[:1100])
    j=t.query("target=='light7' and off<=57 and abs(dt)<3600")
    print('stationary',j[['sensor','utc','off']].to_string(index=False)[:650])
    print('moving',u.query("scenario=='chart' and off<57").sort_values('seconds')[['sensor','utc','off']].to_string(index=False)[:1050])
if __name__=='__main__':scope()
