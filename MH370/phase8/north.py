"""Joint conditional tracks from 18:22; no independent radar fixes between the GA endpoints.
All arc or telephone observations are evaluated at the logged epoch or group mean.
"""
from south import *
from ga_check import refpoints
from functools import lru_cache
from fit import sq
T0=1332.207
LOG=pd.read_csv(ROOT/'logon.csv')
TR=LOG.seconds.to_numpy()
TP=TR[-1]
TC=float(C.t_mean[1])
BC=float(C.mean_hz[1])
SR=ephem(TR)
SC=ephem(TC)
ET=LOG.adjusted.to_numpy()
EF=LOG.corrected_hz.to_numpy()
ST=LOG.sigma.to_numpy()
assert np.all(TR[1:]>TR[:-1]) and len(TR)==8 and TR[-1]==1694.904
REF=refpoints()[1]
TRISE=2500.
TCLOSE=3400.
TDROP=2320.
def track(a):
    return np.degrees(np.arctan2(a[...,3],a[...,4]))%360
def difference(d):
    return (d+180)%360-180
@dataclass(frozen=True)
class North:
    c:Case=Case()
    phase:str='early'
    fl0:float=300.
    dur:float=130.
    lock:float=0.
    detection:str='GA_line'
    along:float=5.
    cross:float=6.
    k0:float=508.
    k_sigma:float=20.
    b0:float=290.
    b_sigma:float=4.
    over:float=.87
    over_sigma:float=.01
    dv:float=55.
    rate:float=0.       # positive rate means fixed descent in fpm; negative fits it
    decel:float=0.      # one-sigma penalty per kt lost between 18:22 and 18:28
    side:float=0.       # one-sigma penalty for change to intermediate track
    readings:str='group'
    c1:float=7.
    r_hz:float=7.
    mid:str='hydro'     # estimate vertical velocity from pressure rate, or differentiate the grid
    def __post_init__(self):
        assert self.phase in ['early','late','during']
        assert self.rate==0 or self.phase=='late'
        assert 90<=self.dur<=180.
        assert not self.c.tas
def params(n):
    extra,lim,h=limits(n.c)
    names=['lon','mach','angle']+extra
    half=n.dur/2
    turn=dict(early=(TP+half+.5,2395.-half),late=(TRISE+half+.5,5450.),
              during=(2395.-half,TRISE+half+.5))[n.phase]
    if n.lock:
        assert turn[0]<=n.lock<=turn[1]
        turn=(n.lock,n.lock)
    fields=[('kt',(350.,550.),.01),('az',(263.,319.),.001),('tm',turn,.05)]
    if n.rate<0:fields.append(('descent',(0.,3600.),1.))
    if n.decel:fields.append(('loss',(-25.,143.),.01))
    if n.side:fields.append(('detour',(-53.,56.),.001))
    for k,l,a in fields:names.append(k);lim.append(l);h.append(a)
    return names,lim,h
def starting(S,M,n,R):
    c=n.c
    p=init(S,M,c,R%5)
    out=[p.copy()]
    for k in params(n)[0][p.shape[1]:]:
        z=dict(kt=[495.,508.,492.,510.,462.],az=[291.,296.,289.,300.,287.],
               tm=dict(early=[2040.,2260.,1810.,1970.,2150.],late=[3040.,2600.,3600.,4100.,2800.],
                       during=[2399.,2450.,2335.,2530.,2370.])[n.phase],
               descent=[2350.,2600.,2200.,2000.,1700.],loss=[30.,80.,0.,70.,42.],
               detour=[22.,37.,-22.,0.,20.])[k]
        out.append(np.array(z)[R%5,None])
    return np.column_stack(out)
def height(t,n,d):
    """Piecewise pressure-altitude trajectories. d = ft/min, fl in 100 ft."""
    low=n.fl0-d*(TRISE-TDROP)/6000.
    rise=(n.c.fl-low)*np.clip((t-TRISE)/(TCLOSE-TRISE),0.,1.)
    return n.fl0-d*np.clip(t-TDROP,0.,TRISE-TDROP)/6000.+rise
def sidecurve(t):
    return np.clip(min(t-T0,TP-t)/100,0.,1.)
def reverse(n,M,z,par,jobs,step,step_turn,query=TC,record=False):
    # For the telephone shape audit query has exactly the same shape as M or is scalar.
    c=n.c
    p=par
    d=p.get('descent',n.rate)
    s=p['tm']+n.dur*.5;f=p['tm']-n.dur*.5
    az=p['az'];kt=p['kt']-p.get('loss',0.)
    V=p['mach']+p.get('change',c.slope)
    kw=c.conditions()
    def south(t,a=999.,t0=None):
        return leg(t,a,V,c.fl if t0 is None else height(t0,n,d),M,fl2=height(t,n,d),**kw)
    # Split at the pressure-altitude breakpoints when they fall within a leg.
    t1=np.maximum(s,TCLOSE)
    t2=np.maximum(s,TRISE)
    t3=np.maximum(s,query)
    legs=[south(t1,z[:,2]),south(t2,t0=t1),south(t3,t0=t2),south(s,t0=t3)]
    a=run(TS[0],z[:,0],z[:,1],legs,step,jobs,False)
    tail=a[:,-1]
    angle=track(tail)
    da=difference(az-angle)
    gs=tail[:,7]/KTS
    def turning(t0,t):
        w=(s-t0)/n.dur;l=(s-t)/n.dur
        return leg(t,angle+w*da,-(gs+(kt-gs)*w),height(t0,n,d),'track',turn=(l-w)*da,
                   speed2=-(gs+(kt-gs)*l),fl2=height(t,n,d),**kw)
    t4=np.clip(TCLOSE,f,s);t5=np.clip(TRISE,f,s);t6=np.clip(query,f,s)
    b=run(s,tail[:,0],tail[:,1],[turning(s,t4),turning(t4,t5),turning(t5,t6),turning(t6,f)],
            step_turn,jobs,False)
    head=b[:,-1]
    # NW ground track and ground speed are constant after 18:28 until the turn.
    def nw(t0,t):
        return leg(t,az,-kt,height(t0,n,d),'track',fl2=height(t,n,d),**kw)
    t7=np.minimum(f,TCLOSE);t8=np.minimum(f,TRISE);t9=np.minimum(f,query);t10=np.minimum(f,TDROP)
    e=run(f,head[:,0],head[:,1],[nw(f,t7),nw(t7,t8),nw(t8,t9),nw(t9,t10),nw(t10,TP)],step,jobs,False)
    call=np.where((query>=s)[:,None],a[:,2],np.where((query>=f)[:,None],b[:,2],e[:,2]))
    # Ground track variants before 18:28. Azimuth excursion is a trapezoid, speed linear in time.
    times=sorted([*TR[:-1],T0]+([T0+100.,TP-100.] if n.side else []),reverse=True)
    pre=[]
    prev=TP
    def sp(t):return -p['kt']+p.get('loss',0.)*((t-T0)/(TP-T0))
    def am(t):return p.get('detour',0.)*sidecurve(t)
    for t in times:
        pre.append(leg(t,az+am(prev),sp(prev),n.fl0,'track',turn=am(t)-am(prev),speed2=sp(t),**kw))
        prev=t
    r=run(TP,e[:,-1,0],e[:,-1,1],pre,step_turn if n.side else step,jobs,False)
    end=r[:,-1]
    log=np.concatenate([r[:,[times.index(u) for u in TR[:-1]]],e[:,-1:]],axis=1)
    # The descent parameter is a pressure-altitude rate. Convert to local geometric m/s.
    if n.rate:
        # A piecewise linear interpolation of height in log pressure has a kink at each level.
        # For 'hydro' differentiate only the moving *pressure surface* on that grid.
        # Add motion through it from hydrostatic balance with local dry-air temperature.
        f0=height(query,n,d)
        hminus,hplus=(f0,f0) if n.mid=='hydro' else (height(query-1,n,d),height(query+1,n,d))
        tmp=run(query,call[:,0],call[:,1],
              [leg(query-1,az,-kt,f0,'track',fl2=hminus,**kw),
               leg(query+1,az,-kt,hminus,'track',fl2=hplus,**kw)],1.,jobs,False)
        vz=(tmp[:,1,9]-tmp[:,0,9])*500.
        if n.mid=='hydro':
            vz-=d*.00508*call[:,12]/np.maximum(216.65,288.15-.0065*30.48*f0)*(1+call[:,9]/6371.)**2
    else:vz=np.zeros_like(gs)
    maxm=np.maximum.reduce([a[:,:,5].max(1),b[:,:,5].max(1),e[:,:,5].max(1),r[:,:,5].max(1)])
    flag=np.bitwise_or.reduce([q[:,-1,15].astype('i') for q in (a,b,e,r)])
    dd=sum(q[:,-1,13] for q in (a,b,e,r))
    bank=np.degrees(np.arctan(abs(da)*R/n.dur*(kt+gs)/2*KTS/9.80665))
    ret=dict(call=call,log=log,end=end,flag=flag,maxm=maxm,dd=dd,da=da,dv=kt-gs,bank=bank,vz=vz,
             head=head,tail=tail)
    if record:
        ret.update(a=a,b=b,e=e,r=r,ta=[t1,t2,t3,s],tb=[t4,t5,t6,f],te=[t7,t8,t9,t10,TP],tr=times)
    return ret
def obs(n,x,p,query=TC):
    c=n.c
    h=x['log'];l=x['call']
    bias=150.+c.bias+p.get('bias',0.)
    kw=dict(nom=nominal(c.plus))
    t,freq=link(TR,h[:,:,0],h[:,:,1],h[:,:,9],h[:,:,3],h[:,:,4],state=SR,
                 bias=bias if np.isscalar(bias) else bias[:,None],**kw)
    call_bto,call=link(query,l[:,0],l[:,1],l[:,9],l[:,3],l[:,4],vz=x['vz'],bias=bias,
                        state=SC if query is TC else None,**kw)
    return t+c.timing-ET,freq-EF,call-BC
def signals(n,dt,df,bc):
    parts=[]
    def push(a):parts.append(a)
    take=n.readings
    if take in ('group','plusT','clock','skipA','skip27','skip600','skipTonly','noR'):
        if take not in ('noR','skipTonly'):
            if take!='skip600':push(dt[:,0]/ST[0])
            if take!='skipA':push((dt[:,1]-(37.5 if take=='clock' else 0.))/ST[1])
            if take!='skip27':push(dt[:,2:5].mean(1)/ST[2])
            push((dt[:,5]+dt[:,7])/(2*ST[5]))
        if take in ('plusT','skipTonly'):push(dt[:,6]/ST[6])
    else:
        idx={'book':[1,5,7],'all':list(range(8)),'ordinary':[0,2,3,4,5,7]}[take]
        push(dt[:,idx]/ST[idx])
    if n.r_hz:push((df[:,5]+df[:,7])/(2*n.r_hz))
    if n.c1:push(bc/n.c1)
    return np.column_stack(parts) if parts else dt[:,:0]
def restrictions(n,x,p):
    ex=x['end']
    ref=REF[n.detection]
    # Resolve geodesic separation parallel and normal to a fixed 290-degree axis.
    a,b,d=GEOD.inv(np.full(len(ex),ref[0]),np.full(len(ex),ref[1]),ex[:,0],ex[:,1])
    dx=d/1852*np.cos((a-290.)*R);dy=d/1852*np.sin((a-290.)*R)
    parts=[]
    if n.along:parts.append(dx/n.along)
    if n.cross:parts.append(dy/n.cross)
    if n.k_sigma:parts.append((p['kt']-n.k0)/n.k_sigma)
    if n.b_sigma:parts.append((p['az']-n.b0)/n.b_sigma)
    if n.decel:parts.append(p['loss']/n.decel)
    if n.side:parts.append(p['detour']/n.side)
    if n.dv:parts.append(np.maximum(abs(x['dv'])-n.dv,0.)/18.)
    if n.over_sigma:parts.append(np.maximum(x['maxm']-n.over,0.)/n.over_sigma)
    parts.append(np.maximum(x['bank']-29.,0.)/3.)
    return np.column_stack(parts),dx,dy
def calculation(S,M,n,p,jobs=9,step=80.,step_turn=9.,detail=False,query=TC):
    par=dict(zip(params(n)[0],p.T))
    z,bt,bf,e=route(S,M,n.c,p,step,jobs)
    r0=resid(n.c,bt,bf,e,z)
    x=reverse(n,M,z[:,0],par,jobs,step,step_turn,query,record=detail)
    dt,df,bc=obs(n,x,par,query)
    r1=signals(n,dt,df,bc)
    r2,dx,dy=restrictions(n,x,par)
    if not detail:return np.column_stack([r0,r1,r2])
    a=summary(S,M,n.c,p,step,jobs=jobs)
    for name,v in par.items():a[name]=v
    a['s_south']=sq(r0);a['s_north']=sq(r1);a['s_motion']=sq(r2)
    a['score']=a.s_south+a.s_north+a.s_motion
    a['flag']|=x['flag']
    for k in ('maxm','dd','da','dv','bank','vz'):a[k]=x[k]
    a['along']=dx;a['cross']=dy
    a['call1']=bc;a['T_time']=dt[:,6];a['T_hz']=df[:,6];a['late_hz']=df[:,[5,7]].mean(1)
    for j in range(8):a['dt'+str(j)]=dt[:,j]
    for k,ref in [('R',x['end']),('early',x['log'][:,0]),('late',x['log'][:,-1]),('F',x['head']),('S',x['tail']),('C',x['call'])]:
        a['x'+k]=ref[:,0];a['y'+k]=ref[:,1]
    a['azC']=track(x['call']);a['ktC']=x['call'][:,7]/KTS
    a['mC']=x['call'][:,5];a['kmC']=x['call'][:,9]
    return a,x,z
def joint(south,n=North(),modes=('geodesic','track','heading'),seeds=2,iterations=19,step=80.,step_turn=9.,
          jobs=9,debug=False,central=False,free_lat=False,seed_list=None):
    keys,lim,h=params(n)
    if seed_list is None:seed_list=np.arange(seeds)
    S,M,R=np.meshgrid(np.array(south,'d'),[MODES[m] for m in modes],seed_list,indexing='ij')
    S,M,R=[a.ravel() for a in (S,M,R)]
    p=starting(S,M,n,R)
    if free_lat:
        lim=[*lim,(22.,41.)];h=[*h,.0001];p=np.column_stack([p,S])
    def fn(i,p):
        lat,pp=(p[:,-1],p[:,:-1]) if free_lat else (S[i],p)
        return calculation(lat,M[i],n,pp,jobs,step,step_turn)
    p,score,w=optimize(fn,p,lim,h,iterations,central=central,debug=debug)
    lat,pp=(p[:,-1],p[:,:-1]) if free_lat else (S,p)
    q,x,z=calculation(lat,M,n,pp,jobs,step,step_turn,True)
    assert np.allclose(q.score,score,atol=1.e-8)
    q['seed']=R
    q['init_lat']=S
    groups=['mode'] if free_lat else ['mode','south']
    q['spread']=q.groupby(groups).score.transform('max')-q.groupby(groups).score.transform('min')
    q['boundary']=np.stack([((abs(v-a)<1.e-5)|(abs(v-b)<1.e-5)) for v,(a,b) in zip(p.T,lim)]).any(0)
    q['bound_t']=np.minimum(abs(q.tm-lim[keys.index('tm')][0]),abs(q.tm-lim[keys.index('tm')][1]))<.05
    q=q.sort_values(['flag','score'],kind='stable')
    if not free_lat:q=q.drop_duplicates(groups)
    return q.reset_index(drop=True)
def show(q):
    a=q.copy();a['utc']=a.tm.map(utc)
    keys='case mode south lon mach turn score s_south s_north s_motion kt az utc descent detour loss along cross call1 c2 T_time maxm bank boundary'.split()
    print(a[[k for k in keys if k in a]].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    st=time.time()
    for n in [North(),North(phase='late'),North(phase='late',rate=-1),North(phase='during'),North(side=30),North(decel=60),North(c=Case(free='angle',pivot=11400.))]:
        q=joint([26,32,35,37,39],n,seeds=3,free_lat=True,iterations=25)
        print(n.phase,n.rate,n.side,n.decel,n.c.free,round(time.time()-st,1),flush=True)
        show(best(q))
