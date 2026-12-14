"""Alternative post-turn speed and pressure-height schedules. Course adjustment independently optional."""
from early_grid import *
from boeing import Range,F0,REFERENCE,HOURS,TARGET,temp
from predictive import design
@lru_cache(None)
def table():
    return Range()
@dataclass(frozen=True)
class Flight:
    e:Early
    steps:tuple=()
    slowdown:float=0.
    fuel:float=0.       # scale in equivalent minutes; 0: fitted without endurance
    temperature:float=.003
    scale:float=1.
    initial:float=F0
    def limits(self):
        fields,lim,h=self.e.limits()
        return fields,lim,h
    def altitude(self,t):
        f=self.e.n.c.fl
        value=np.asarray(t)*0.+f
        for begin,end,target in self.steps:
            value=value+(target-f)*np.clip((np.asarray(t)-begin)/(end-begin),0.,1.)
            f=target
        return value
    def ramp(self,t):
        return np.clip((np.asarray(t)-TS[0])/(TARGET-TS[0]),0.,1.)
    def cruise(self,t,P):
        return P['mach']-self.slowdown*self.ramp(t)+P.get('change',0.)*(1.-self.adjust(t))
    def adjust(self,t):
        return np.clip((np.asarray(t)-self.e.n.c.pivot+45.)/90.,0.,1.)
    def cuts(self):
        c=self.e.n.c
        times=set(TS)
        if c.free in ['speed','angle','both']:times.update([c.pivot-45.,c.pivot+45.])
        if self.slowdown:times.add(TARGET)
        for i,j,f in self.steps:
            assert min(TS)<i<j<max(TS) and not any((TS>=i)&(TS<=j))
            times.update([i,j])
        return sorted(times)
    def legs(self,P,M,times,az):
        g=self.e.n.c.conditions()
        h=self.altitude(np.array(times))
        a=np.array(self.adjust(np.array(times)))
        z=np.array(self.ramp(np.array(times)))
        def v(i):
            return P['mach']-self.slowdown*z[i]+P.get('change',0.)*(1-a[i])
        return [leg(t,az if not i else 999.,v(i),h[i],M,turn=-P.get('turn',0.)*(a[i+1]-a[i]),
                      fl2=h[i+1],speed2=v(i+1),**g) for i,t in enumerate(times[1:])]
def segment(S,M,h,p,step=80.,jobs=6,more=()):
    c=h.e.n.c
    P=dict(zip(h.limits()[0],p.T))
    times=sorted(set(h.cuts())|set(more))
    assert times[0]==TS[0] and times[-1]==TS[-1]
    # Start from the last arc and integrate backwards to 19:41.
    legs=h.legs(P,M,times[::-1],P['angle'])
    z=run(TS[-1],P['lon'],-S,[leg(TS[-1],P['angle'],h.cruise(TS[-1],P),h.altitude(TS[-1]),M,
          **c.conditions())]+legs,step,jobs,False)[:,::-1]
    u=z[:,np.searchsorted(times,TS)]
    height_km=u[:,:,9].copy()
    if c.horizon>=0:height_km[:,-1]=c.horizon
    bias=150+c.bias+P.get('bias',np.zeros_like(S))
    bt,bf=link(TS,u[:,:,0],u[:,:,1],height_km,u[:,:,3],u[:,:,4],state=SS,nom=nominal(c.plus),bias=bias[:,None])
    return u,bt+c.timing,bf,z,np.array(times),P
def proxy(h,x,z,t):
    # Time-weighted level burn plus an energy-height term.
    # This is a low-cost approximation only; compare it to the separate route replay.
    n=h.e.n
    d,t0=[],[]
    for k in ('e','b','a'):
        d.append(x[k][:,::-1,:])
        t0.extend(x['t'+k][::-1])
    d.append(z)
    t0.extend(list(t))
    v=np.concatenate(d,axis=1)
    u=np.stack(np.broadcast_arrays(*t0),axis=1)
    assert np.max(abs(u[:,0]-REFERENCE))<1.e-4 and np.min(np.diff(u,axis=1))>-.001
    # Sample both endpoints of all long south segments; north time nodes include climb start/end.
    fl=height(u,n,(-x['vz']/.00508)[:,None] if n.rate else 0.)
    fl[:, -len(t):]=h.altitude(t)
    # Recover exact pressure rate from the optimised state, if present.
    if 'requested_rate' in x:fl[:,:-len(t)]=height(u[:,:-len(t)],n,x['requested_rate'][:,None])
    mach=v[:,:,5]
    H,gap,lo,hi=table().predict(mach,fl,True)
    rate=(1+h.temperature*(v[:,:,12]-temp(fl))*(1+.2*mach**2))/H
    time=np.diff(np.minimum(u,TARGET),axis=1)/3600.
    load=((rate[:,:-1]+rate[:,1:])*.5*time).sum(1)*F0
    dh=(v[:,-1,9]-v[:,0,9])*1000+(v[:,-1,8]**2-v[:,0,8]**2)/19.6133
    kg=h.scale*(load+dh/304.8*45.)
    slack=(h.initial/kg-1)*HOURS*60
    return slack,kg,gap.max(1),mach.max(1),mach.min(1)
def calc(S,M,h,p,jobs=6,step=80.,turnstep=9.,detail=False):
    e=h.e;n=e.n;c=n.c
    us,bt,bf,z,t,P=segment(S,M,h,p,step,jobs)
    r0=resid(c,bt,bf,P,us)
    x=reverse(n,M,us[:,0],P,jobs,step,turnstep,record=detail or bool(h.fuel))
    dt,df,bc=obs(n,x,P)
    r1=signals(n,dt,df,bc)
    r3,begin,hx,hy=back(e,x,P,step,jobs)
    r2,dx,dy=restrictions(n,x,P)
    if n.rate:x['requested_rate']=P.get('descent',np.full(len(S),n.rate))
    if detail or h.fuel:
        slack,kg,gap,vmax,vmin=proxy(h,x,z,t)
    pieces=[r0,r1,r2,r3]
    if h.fuel:pieces.extend([(slack/h.fuel)[:,None],(gap/.01)[:,None]])
    scores=np.column_stack(pieces)
    if not detail:return scores
    data=dict(mode=np.array(list(MODES))[M],south=S,**P,score=sq(scores),fit=sq(scores[:,:-2]) if h.fuel else sq(scores),
               s_south=sq(r0),s_north=sq(r1),s_motion=sq(r2)+sq(r3),slack=slack,kg=kg,clip=gap,
               max_mach=np.maximum(x['maxm'],vmax),min_mach=vmin,
               flag=x['flag']|us[:,0,15].astype('i'),xR=x['end'][:,0],yR=x['end'][:,1],x02=begin[:,0],y02=begin[:,1],
               s02=begin[:,7]/KTS,b02=track(begin),nm4=begin[:,13]/1.852,nm5=x['end'][:,13]/1.852,
               xC=x['call'][:,0],yC=x['call'][:,1],call1=bc,c2=bf[:,4]-BF[4],T_time=dt[:,6],T_hz=df[:,6],
               lon1941=us[:,0,0],lat1941=us[:,0,1],az1941=track(us[:,0]),gs0019=us[:,-1,7]/KTS,az0019=track(us[:,-1]),
               km0019=us[:,-1,9],bank=x['bank'],end_mach=us[:,-1,5],
               delay0019=bt[:,-1]-BT[-1],bto5=np.mean((bt[:,[0,1,2,3,5]]-BT[[0,1,2,3,5]])**2,axis=1)**.5,
               bfo5=np.mean((bf[:,[0,1,2,3,5]]-BF[[0,1,2,3,5]])**2,axis=1)**.5,level_hz=bf[:,-1])
    for j,k in enumerate(EVENTS):
        if j!=4:data['delay_'+k]=bt[:,j]-BT[j]
        if j!=6:data['hz_'+k]=bf[:,j]-BF[j]
    a=pd.DataFrame(data)
    return a,x,z,t,us
def fit(h,lat=(26.,31.,34.,36.,38.,40.),modes=tuple(MODES),seeds=3,iterations=21,step=80.,turnstep=9.,
        jobs=6,profile=False,start=None,debug=False):
    names,lim,d=h.limits()
    if start is None:
        S,M,R=np.meshgrid(np.array(lat,'d'),[MODES[m] for m in modes],np.arange(seeds),indexing='ij')
        S,M,R=[a.ravel() for a in (S,M,R)]
        p=h.e.init(S,M,R)
    else:
        S=start.south.to_numpy(float)
        M=start['mode'].map(MODES).to_numpy(int)
        R=np.arange(len(S))
        p=start[names].to_numpy(float)
    if not profile:
        lim=lim+[(22.,41.)];d=d+[.0001];p=np.column_stack([p,S])
    def fn(i,v):
        lat,pp=(S[i],v) if profile else (v[:,-1],v[:,:-1])
        return calc(lat,M[i],h,pp,jobs,step,turnstep)
    p,score,_=optimize(fn,p,lim,d,iterations,debug=debug)
    lat,pp=(S,p) if profile else (p[:,-1],p[:,:-1])
    q,_,_,_,_=calc(lat,M,h,pp,jobs,step,turnstep,True)
    assert np.allclose(q.score,score,atol=1.e-8)
    q['seed']=R;q['init_lat']=S
    q['boundary']=np.stack([((abs(v-a)<2.e-5)|(abs(v-b)<2.e-5)) for v,(a,b) in zip(p.T,lim)]).any(0)
    q['bound_t']=np.minimum(abs(q.tm-lim[names.index('tm')][0]),abs(q.tm-lim[names.index('tm')][1]))<.05
    q['utc']=q.tm.map(utc)
    groups=['mode','south'] if profile else ['mode']
    q['gap']=q.score-q.groupby(groups).score.transform('min')
    q['near']=((q.gap<.0001)&(q.flag==0)).groupby([q[k] for k in groups]).transform('sum')
    q=q.sort_values(['flag','score'],kind='stable')
    if profile:q=q.drop_duplicates(groups)
    return q.reset_index(drop=True)
def demo():
    st=time.time()
    for family in ['base','angle1','both1']:
        e=design('shift','none',family)
        s=Flight(e)
        for h in (s,replace(s,fuel=15.),replace(s,slowdown=.035,fuel=15.),replace(s,steps=((7200.,8000.,370.),(14400.,15200.,390.)),slowdown=.035,fuel=15.)):
            a=best(fit(h)).iloc[0]
            print(family,h.steps,h.fuel,h.slowdown,a['mode'],[round(float(a[k]),3) for k in ('south','lon','mach','score','fit','slack','clip','near')],round(time.time()-st,1),flush=True)
if __name__=='__main__':demo()
