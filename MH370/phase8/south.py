"""Conditional least-squares profiles from 19:41. No claims of posterior probability."""
from propagate import *
from fit import optimize
from dataclasses import dataclass,asdict,replace
import time
BURSTS=pd.read_csv(ROOT/'observations.csv')
CALLS=pd.read_csv(ROOT/'calls.csv')
FIRST=BURSTS[(BURSTS.seconds>0)&BURSTS.channel.isin(['R600','R1200'])].copy().reset_index(drop=True)
C=CALLS.query("segment=='all'").set_index('call')
EVENTS=['1941','2041','2141','2241','2314','0011','0019']
def southdata():
    a=FIRST.iloc[7:-1]
    assert len(a)==6 and a.bto_7820.iloc[0]==11500 and a.bto_7820.iloc[-1]==18400
    return tuple(np.insert(a[key].to_numpy(float),4,z) for key,z in
                 [('seconds',C.t_mean[2]),('bto_7820',np.nan),('bfo',C.mean_hz[2])])
TS,BT,BF=southdata()
SS=ephem(TS)
H0=35788.12
def nominal(plus):
    return NOM if plus else frame(64.5,0.,H0)[0]
@dataclass(frozen=True)
class Case:
    fl:float=350.
    plus:int=1
    wind:float=1.
    met:int=0
    temp:float=0.
    east:float=0.
    north:float=0.
    mag:int=0
    offset:float=0.
    tas:int=0
    bias:float=0.
    timing:float=0.
    horizon:float=6.096
    ratio:float=1.
    final:str='R600' # also 'skip', 'both', '7820', '7812'
    slope:float=0. # override speed scale on pre-turn segment if applicable
    free:str='none'  # angle, speed, both, or bias
    pivot:float=14950.
    hold:str='2314'
    vmin:float=.73
    vmax:float=.85
    bfo_scale:float=7.
    def conditions(self):
        return dict(wind=self.wind,met=self.met,temp=self.temp,magidx=self.mag,offset=self.offset,east=self.east,north=self.north)
def guess(S):
    s=np.asarray(S)
    x=np.interp(s,[20,24,26,30,33,35,37,39,40,41,42],[105.97,103.32,101.3,98.3,95.25,92.85,89.96,86.38,84.3,81.85,79.4])
    for it in range(5):
        b=link(TS[-1],x,-s,6.096,0.,0.)[0]-18400
        dx=link(TS[-1],x+.01,-s,6.096,0.,0.)[0]-18400-b
        x-=.01*b/dx
    return x
def limits(c):
    extra={'angle':('turn',),'speed':('change',),'both':('turn','change'),'bias':('bias',),'none':()}[c.free]
    lim=dict(turn=(-12.,12.),change=(-.05,.05),bias=(-16,16))
    h=dict(turn=.001,change=1e-5,bias=.02)
    base=[(75.,110.),(c.vmin,c.vmax),(125.,237.)]
    return list(extra),base+[lim[k] for k in extra],[1e-4,1.e-5,.001]+[h[k] for k in extra]
def init(S,M,c,seed):
    x=guess(S)
    az=180+2.3*(S-34)+np.where(M>=2,8.,0.)-np.where(M%2,1.,0.)
    mach=(.775+np.array([0.,.04,-.025,.065,-.04])[seed])*np.ones_like(S)
    if c.tas:mach+=.025
    p=[x,mach,az+np.array([0.,3.,-3.,6.,-6.])[seed]]
    for name in limits(c)[0]:
        delta=np.array([0.,.5,-.5,-1.,1.])[seed]
        p.append(np.where(name=='change',.03*delta,7.*delta))
    return np.column_stack(p)
def route(S,M,c,p,step=90.,jobs=9):
    x,m,az=p[:,:3].T
    par=dict(zip(limits(c)[0],p.T[3:]))
    turn=par.get('turn',0.);change=par.get('change',c.slope)
    # TAS parameterization is standard-atmosphere Mach converted once into kt.
    speed=lambda v:v*np.sqrt(1.4*287.05287*max(216.65,288.15-.0065*30.48*c.fl))/KTS if c.tas else v
    kw=c.conditions()
    def lg(t,angle,dv=0.,ratio=1.,offset=0.):
        return leg(t,angle,speed(m+dv)*ratio,c.fl,M,turn=offset,**kw)
    legs=[lg(TS[-1],az,ratio=c.ratio)]
    keep=[0]
    for i in range(5,-1,-1):
        # A 90 s continuous change in the control coordinate, between bursts.
        if ('turn' in par or 'change' in par or c.slope) and TS[i]<c.pivot<TS[i+1]:
            assert TS[i]+45<c.pivot<TS[i+1]-45
            legs.append(lg(c.pivot+45,999.))
            legs.append(leg(c.pivot-45,999.,speed(m),c.fl,M,turn=turn,speed2=speed(m+change),**kw))
        legs.append(lg(TS[i],999.,change if TS[i]<c.pivot else 0.,c.ratio if i==5 else 1.))
        keep.append(len(legs)-1)
    z=run(TS[-1],x,-S,legs,step,jobs=jobs,validate=False)[:,keep[::-1]]
    # Ground velocity at 00:11 evaluated on earlier cruise side, even if speed changes thereafter.
    if c.ratio!=1:
        a=z[:,5,:]
        zz=run(TS[5],a[:,0],a[:,1],[lg(TS[5],a[:,2])],step,jobs=jobs,validate=False)[:,0]
        z[:,5,3:13]=zz[:,3:13]
    h=z[:,:,9].copy()
    if c.horizon>=0:h[:,-1]=c.horizon
    f=par.get('bias',np.zeros_like(x))
    bt,bf=link(TS,z[:,:,0],z[:,:,1],h,z[:,:,3],z[:,:,4],bias=150+c.bias+f[:,None],state=SS,nom=nominal(c.plus))
    return z,bt+c.timing,bf,par
def resid(c,bt,bf,par,z):
    a=bt-BT
    b=bf-BF
    omit=c.hold if isinstance(c.hold,tuple) else (c.hold,)
    ai=[j for j in (0,1,2,3,5) if EVENTS[j] not in omit]
    bi=[j for j in range(6) if EVENTS[j] not in omit]
    pieces=[a[:,ai]/29,b[:,bi]/c.bfo_scale]
    if '0019' not in omit:
        if c.final in ('R600','both'):pieces.append(a[:,6]/62)
        if c.final in ('7820','7812','both'):
            # Timing at the second burst includes 8 s horizontal motion; no vertical extrapolation.
            j=z[:,-1]
            x,y,_=GEOD.fwd(j[:,0],j[:,1],np.degrees(np.arctan2(j[:,3],j[:,4])),8.027*j[:,7])
            b2=link(22777.443,x,y,c.horizon if c.horizon>=0 else j[:,9],j[:,3],j[:,4])[0]+c.timing
            pieces.append((b2-(18410. if c.final=='7812' else 18380.))/43)
    if 'bias' in par:pieces.append(par['bias']/5.)
    return np.column_stack(pieces)
def summary(S,M,c,p,step=90.,jobs=9,detail=False):
    z,bt,bf,par=route(S,M,c,p,step,jobs)
    r=resid(c,bt,bf,par,z)
    sc=np.sum(r*r,axis=1)
    ux=z[:,0,:];ex=z[:,-1,:]
    q=dict(mode=np.array(list(MODES))[M],south=S,lon=p[:,0],mach=p[:,1],angle=p[:,2],
           score=sc,flag=ux[:,15].astype('i'),lon1941=ux[:,0],lat1941=ux[:,1],
           gs1941=ux[:,7]/KTS,track1941=np.degrees(np.arctan2(ux[:,3],ux[:,4]))%360,
           track0019=np.degrees(np.arctan2(ex[:,3],ex[:,4]))%360,gs0019=ex[:,7]/KTS,
           km1941=ux[:,9],km0011=z[:,5,9],ground_km=ux[:,13],air_km=ux[:,14],
           min_mach=z[:,:,5].min(1),max_mach=z[:,:,5].max(1),min_deg=z[:,:,6].min(1),
           bto_rms5=np.mean((bt[:,[0,1,2,3,5]]-BT[[0,1,2,3,5]])**2,axis=1)**.5,
           bfo_rms5=np.mean((bf[:,[0,1,2,3,5]]-BF[[0,1,2,3,5]])**2,axis=1)**.5,
           c2=bf[:,4]-BF[4],r600=bt[:,6]-BT[6],level_hz=bf[:,6])
    q.update(par)
    for j,evt in enumerate(EVENTS):
        if j!=4:q['delay_'+evt]=bt[:,j]-BT[j]
        if j!=6:q['hz_'+evt]=bf[:,j]-BF[j]
        if detail:
            for k,name in enumerate(OUT):q[name+'_'+evt]=z[:,j,k]
    return pd.DataFrame(q)
def solve(south,case=Case(),modes=tuple(MODES),seeds=2,step=90.,iterations=13,jobs=9,debug=False,detail=False):
    S,M,R=np.meshgrid(np.array(south,'d'),[MODES[m] for m in modes],np.arange(seeds),indexing='ij')
    S,M,R=[a.ravel() for a in (S,M,R)]
    extra,lim,h=limits(case)
    p=init(S,M,case,R)
    def fn(i,p):
        z,bt,bf,par=route(S[i],M[i],case,p,step,jobs=jobs)
        return resid(case,bt,bf,par,z)
    p,score,w=optimize(fn,p,lim,h,iterations,debug=debug)
    q=summary(S,M,case,p,step,jobs=jobs,detail=detail)
    assert np.allclose(q.score,score,atol=1.e-9)
    q['seed']=R
    q['spread']=q.groupby(['mode','south']).score.transform('max')-q.groupby(['mode','south']).score.transform('min')
    q['boundary']=np.stack([((abs(v-a)<1.e-6)|(abs(v-b)<1.e-6)) for v,(a,b) in zip(p.T,lim)]).any(0)
    q=q.sort_values(['flag','score'],kind='stable').drop_duplicates(['mode','south'])
    return q.sort_values(['mode','south']).reset_index(drop=True)
def best(q,groups=('mode',)):
    return q[q.flag==0].sort_values('score').drop_duplicates(list(groups))
if __name__=='__main__':
    start=time.time()
    q=solve(np.arange(25.,41.1,.25),seeds=3,debug=True)
    print('time',time.time()-start,len(q))
    print(best(q)[['mode','south','lon','mach','angle','score','flag','lat1941','lon1941','track1941','c2','r600','level_hz','spread','boundary']].round(3).to_string(index=False))
    q.to_csv(CACHE/'baseline.csv',index=False)
