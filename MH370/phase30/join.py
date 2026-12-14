"""Both directions from a sighting, with a continuous ground-track program near Sumatra.
Explicitly separate observations and conditional motion scales. Times in seconds after 18:00 UTC.
"""
from pathlib import Path
import sys
ROOT30=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT30.parent/'phase28'))
from onward import *
from dataclasses import asdict
import time
import early
from hashlib import sha256
POINTS30=[0,108,126,161,184,78,46,125]
CACHE30=ROOT30/'.cache'
CACHE30.mkdir(exist_ok=True)
def store(df,f):write(df,str(ROOT30/f),'%.11g')
@dataclass(frozen=True)
class Series:
    lock:float=0.
    dur:float=175.
    skew:float=0.
    end:float=1572.
    climb:float=0.
    start:str='GA'
    bank:float=25.
    offset:float=75.
    hidden:int=0
    free:int=0
    fixed:float=0.
    pivot:float=0.
    def south(self):return Trial(fit='all',pivot=self.pivot,amin=180.,amax=190.,fixed=self.fixed)
    def spec(self):
        par,lim,h=self.south().param()
        d=[('end_t',(self.lock,self.lock) if self.lock else (n.TP+max(self.dur,214.)+1.,2395.),.015),
           ('north_deg',(265.,330.),.0005),('north_kt',(380.,549.),.005),
           ('offset',(-self.offset,self.offset),.0005),('last_deg',(277.,303.),.0005),
           ('last_kt',(400.,555.),.005),('initial_kt',(460.,565.),.005)]
        for k,b,v in d:par.append(k);lim.append(b);h.append(v)
        return par,lim,h
def trials():
    a=Series()
    chart=replace(a,lock=B,dur=B-A,skew=.38,end=O)
    for code,c in [('flex',a),('chart',chart),('186',replace(chart,fixed=186.)),
                   ('no_offset',replace(a,offset=0.)),('free_earlier',replace(a,free=1)),
                   ('short',replace(a,dur=120.)),('long',replace(a,dur=214.,skew=.38)),
                   ('climb',replace(a,climb=300.)),('chart_climb',replace(chart,climb=300.)),
                   ('fan',replace(a,start='fan')),('weak_bank',replace(a,bank=15.)),
                   ('no_phone',replace(a,hidden=1)),('no_final',replace(a,hidden=2))]:
        yield code,c
    for stamp in [2010,2110,2210,2255,2340]:
        z=(stamp//100-18)*3600+stamp%100*60
        yield str(stamp),replace(a,pivot=z)
        if stamp==2110:
            yield '2110_chart',replace(chart,pivot=z)
            yield '2110_climb',replace(a,pivot=z,climb=300.)
            yield '2110_no_final',replace(a,pivot=z,hidden=2)
            yield '2110_fan',replace(a,pivot=z,start='fan')
def smooth(v,r=.10):
    v=np.clip(v,0.,1.)
    return (v-np.minimum(v,r)+.5*np.minimum(v,r)**2/r-.5*np.maximum(v-1+r,0.)**2/r)/(1.-r)
def radar_legs(c,p,lev):
    # Fraction s of the two-turn maneuver. Allow unequal end courses.
    t1=c.end
    times=sorted(set([R0,*n.TR[:-1],*np.linspace(R0,t1,17)]),reverse=True)
    def x(t):
        s=(t-R0)/(t1-R0)
        q0=p['last_deg'];q1=p['north_deg']
        peak=.5*(q0+q1)+p['offset']
        u=q0+(peak-q0)*smooth(2*s)+(q1-peak)*smooth(2*s-1)
        k=p['last_kt']+(p['north_kt']-p['last_kt'])*np.clip(s,0.,1.)
        return u,-k
    l=[];h,g=x(n.TP)
    for t in times:
        u,k=x(t)
        l.append(pr.leg(t,h,g,lev,turn=u-h,speed2=k))
        h,g=u,k
    return times,l
def northwest(c,lev,t,x,y,p,jobs=6,short=False):
    a=p['end_t'];b=a-c.dur
    k=p['north_kt'];u=p['north_deg']
    s=p['angle'];m=p['mach']
    fl=lev*0+c.climb if c.climb else lev
    # End the climb at the sighting, or preserve an entirely level segment.
    ta=np.maximum(n.TRISE,a)
    tail=[pr.leg(ta,s,m,lev,fl2=fl),pr.leg(a,s,m,fl)]
    z=pr.run(t,x,y,tail,60.,jobs,False)
    g=z[:,-1,7]/K
    l=[]
    def prog(v):
        w=smooth(v)
        w=w+c.skew*w*(1.-w)
        return u+(s-u)*w,-k+(k-g)*v
    u0,v0=prog(1.)
    ts=[];nf=14 if short else 28
    for v in np.linspace(1.,0.,nf+1)[1:]:
        w=prog(v)
        ts.append(b+v*c.dur)
        l.append(pr.leg(ts[-1],u0,v0,fl,turn=w[0]-u0,speed2=w[1]))
        u0,v0=w
    l.append(pr.leg(n.TP,u,-k,fl))
    r=pr.run(a,*z[:,-1,:2].T,l,7.5 if short else 3.5,jobs,False)
    times,pre=radar_legs(c,p,fl)
    h=pr.run(n.TP,*r[:,-1,:2].T,pre,5.,jobs,False)
    logs=np.concatenate([h[:,[times.index(w) for w in n.TR[:-1]]],r[:,-1:]],axis=1)
    end=h[:,-1]
    e=pr.run(R0,*end[:,:2].T,[pr.leg(early.START,p['last_deg'],-p['last_kt'],fl,'geodesic',speed2=-p['initial_kt'])],70.,jobs,False)[:,0]
    # Shape audit at all 51 epochs follows separately. Here use the wings-level tangent at call mean time.
    call=pr.run(a,*z[:,-1,:2].T,[pr.leg(n.TC,s,m,fl)],40.,jobs,False)[:,0]
    x0,y0=early.EARLY[c.start]
    dx=(e[:,0]-x0)*111.32*np.cos(RAD*y0)
    dy=(e[:,1]-y0)*110.60
    dt,bf=n.link(n.TR,logs[:,:,0],logs[:,:,1],logs[:,:,9],logs[:,:,3],logs[:,:,4],state=n.SR)
    dt=dt-n.ET;bf=bf-n.EF
    df=n.link(n.TC,call[:,0],call[:,1],call[:,9],call[:,3],call[:,4],state=n.SC)[1]-n.BC
    d=np.column_stack([dt[:,0],dt[:,1],dt[:,2:5].mean(1),dt[:,[5,7]].mean(1)])
    north=d/np.array([62.,43.,29.,29.])
    fn=bf[:,[5,7]].mean(1)
    north=np.column_stack([north,fn/7.])
    if c.hidden!=1:north=np.column_stack([north,df/7.])
    start=np.column_stack([dx/(1.5*1.852),dy/(1.5*1.852),(p['initial_kt']-519.406)/9.8,
                           n.difference(n.track(e)-289.707)/1.075,(p['initial_kt']-p['last_kt'])/45.])
    if c.free:start=start[:,:0]
    # Maximum turn rates under the piecewise linear ground-course program, ignoring wind shear.
    w=.5*(p['last_deg']-p['north_deg'])
    srate=(abs(w)+abs(p['offset']))/((c.end-R0)*.5*.9)
    ob=np.rad2deg(np.arctan(srate*RAD*np.maximum(p['last_kt'],k)*K/9.80665))
    mrate=abs(u-s)/(.9*c.dur)*(1+abs(c.skew))
    mb=np.rad2deg(np.arctan(mrate*RAD*np.maximum(k,g)*K/9.80665))
    mx=np.maximum.reduce([e[:,5],h[:,:,5].max(1),r[:,:,5].max(1),z[:,:,5].max(1)])
    dynamics=np.column_stack([(k-p['last_kt'])/45.,np.maximum(abs(k-g)-55.,0.)/18.,
                  np.maximum(mx-.87,0.)/.01,np.maximum(ob-c.bank,0.)/3.,np.maximum(mb-c.bank,0.)/3.])
    if c.free:
        # Broader endpoint-only alternative at 18:22, avoiding double use of the radar.
        rx,ry=n.REF['GA_line']
        dynamics=np.column_stack([dynamics,(end[:,0]-rx)*110.5/10.,(end[:,1]-ry)*110.6/10.,
                          (p['last_kt']-507.8)/20.,(p['last_deg']-289.03)/3.])
    return (north,start,dynamics),locals()
def calc(c,p,a,jobs=6,detail=False,step=85.,short=True):
    par,_,_=c.spec()
    t,x,y,lev=a.T
    kw=dict(zip(par,p.T))
    qs=c.south()
    dt,df,z=fly(t,x,y,lev,np.zeros(len(t)),p,qs,step,jobs)
    res=losses(qs,dt,df)
    if c.hidden==2:res=np.delete(res,5,axis=1)
    (north,early0,dyn),v=northwest(c,lev,t,x,y,kw,jobs,short)
    rt=np.column_stack([res,north,early0,dyn])
    if not detail:return rt
    end=v['end'];e=v['e']
    d=dict(**kw,south=-z[:,-1,1],lon=z[:,-1,0],score=sq(rt),s_south=sq(res),s_north=sq(north),
          s_radar=sq(early0),s_motion=sq(dyn),fl=lev,b_turn=v['mb'],b_offset=v['ob'],max_m=v['mx'],
          entry_kts=v['g'],near_02=np.hypot(v['dx'],v['dy']),x02=e[:,0],y02=e[:,1],
          x22=end[:,0],y22=end[:,1],near_22=km(end[:,:2],n.REF['GA_line']),
          flown_nm=e[:,13]/1.852,t_gap=v['dt'][:,6],f28=v['fn'],call1=v['df'],call2=df[:,4],
          last=dt[:,6],dt1941=dt[:,0],x28=v['logs'][:,-1,0],y28=v['logs'][:,-1,1],
          flag=z[:,-1,15]+v['r'][:,-1,15]+v['h'][:,-1,15]+e[:,15])
    for i in range(4):d[f't{i}']=v['d'][:,i]
    return pd.DataFrame(d),v,z
def points():
    q=pd.read_csv(WORK/'points.csv.gz')
    return q[q.component.isin(POINTS30)&(q.fl<=400)].copy()
def solve(c,seeds=3,jobs=6,maxiter=22):
    q=pd.concat([points().assign(seed=j) for j in range(seeds)],ignore_index=True)
    v=q.seed.to_numpy()
    a=q[['t','x','y','fl']].to_numpy()
    par,lim,step=c.spec()
    z=dict(angle=[186.,185.,188.,182.,185.],mach=[.82,.77,.84,.74,.80],turn=[0.,-6.,-2.,5.,-7.],
       end_t=[2350.,2160.,2000.,2270.,2320.],north_deg=[298.,291.,301.,284.,298.],north_kt=[490.,485.,514.,440.,495.],
       offset=[45.,25.,0.,-15.,50.],last_deg=[289.4,289.,290.,288.,289.],
       last_kt=[505.,490.,515.,475.,508.],initial_kt=[519.,515.,520.,518.,513.])
    p=np.column_stack([np.array(z[name])[v] for name in par])
    def fn(i,p):return calc(c,p,a[i],jobs)
    m,score,dp=optimize(fn,p,lim,step,maxiter)
    df,_,_=calc(c,m,a,jobs,True)
    assert np.max(abs(df.score-score))<.0001 and not df.flag.any()
    df['component']=q.component;df['seed']=v
    df['at_bound']=np.column_stack([((abs(u-lo)<.00001)|(abs(u-hi)<.00001))&(lo!=hi) for u,(lo,hi) in zip(m.T,lim)]).any(1)
    df['spread']=df.groupby(['component','fl']).score.transform('max')-df.groupby(['component','fl']).score.transform('min')
    return df.sort_values('score').drop_duplicates(['component','fl'])
def run():
    start=time.monotonic()
    allrows=[]
    key=sha256(Path(__file__).read_bytes()+(WORK/'onward.py').read_bytes()).hexdigest()[:12]
    for name,c in trials():
        path=CACHE30/f'{key}_{name}.csv'
        if not path.exists():
            a=solve(c)
            a.to_csv(path,index=False)
        a=pd.read_csv(path)
        print(name,'seconds',round(time.monotonic()-start,1),a.groupby('component').score.min().round(2).to_list(),flush=True)
        allrows.append(a.assign(scenario=name))
        if 'test' in sys.argv and name=='chart':return
    q=pd.concat(allrows,ignore_index=True)
    store(q,'joined.csv.gz')
    store(pd.DataFrame([dict(scenario=k,**asdict(c)) for k,c in trials()]),'spec.csv')
    a=q.drop_duplicates(['component','scenario'])
    store(a,'best.csv')
if __name__=='__main__':run()
