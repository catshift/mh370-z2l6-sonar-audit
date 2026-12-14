"""Direct forward tests conditional on an optical point. No radar, fuel or BFO in the primary fit."""
from rhumb import *
from fit import optimize,sq
from dataclasses import dataclass,replace
E=n.EVENTS
TT=n.TS
SPEED_END=22650.
EARLY=[0,1,2,3,5]
LEVELS=np.arange(300.,411.,10.)
NAMES=list(pr.MODES)
@dataclass(frozen=True)
class Trial:
    source:str='sheet'
    fit:str='time5'  # time5 and time6 never use frequency
    style:str='mach'
    schedule:float=0.
    fixed:float=0.
    amin:float=155.
    amax:float=211.
    h:float=6.096
    ratio:float=1.
    bias:float=0.
    timing:float=0.
    wind:float=1.
    east:float=0.
    north:float=0.
    temp:float=0.
    met:int=0
    pivot:float=0.
    vmin:float=.73
    vmax:float=.85
    drift:float=0.
    bearing:float=0.
    miss:float=0.
    def param(self):
        q=['angle','mach']
        limits=[(self.fixed,self.fixed) if self.fixed else (self.amin,self.amax),(self.vmin,self.vmax)]
        steps=[.0005,.000002]
        if self.pivot:
            q.append('turn');limits.append((-12.,12.));steps.append(.0005)
        if self.drift:
            q.append('dm');limits.append((-self.drift,self.drift));steps.append(.000002)
        return q,limits,steps
def fly(t,x,y,lev,mode,p,c,step=60.,jobs=6,extra=False):
    d=dict(zip(c.param()[0],p.T))
    angle,m=d['angle'],d['mach']
    delta=d.get('dm',c.schedule)
    kw=dict(met=c.met,wind=c.wind,east=c.east,north=c.north,temp=c.temp)
    def speed(s):
        v=m+delta*np.clip((s-t)/(SPEED_END-t),0.,1.)
        if c.style!='mach':
            v=v/K*np.sqrt(1.4*287.05287*np.maximum(216.65,288.15-.0065*30.48*lev))
        if c.style=='ground':v=-v
        return v
    if c.style=='ground':assert not np.isin(mode,[1,3]).any()
    last=t;legs=[];know=[]
    for i,t1 in enumerate(TT):
        ratio=c.ratio if i==6 else 1.
        def legto(end,turn=0.):
            nonlocal last
            r=pr.leg(end,angle if not legs else 999.,speed(last)*ratio,lev,mode,turn=turn,speed2=speed(end)*ratio,**kw)
            last=end
            legs.append(r)
        if c.pivot and i>0 and TT[i-1]<c.pivot<TT[i]:
            assert TT[i-1]+45<c.pivot<TT[i]-45.
            legto(c.pivot-45.)
            legto(c.pivot+45.,d['turn'])
        if i==6:legto(SPEED_END)
        legto(t1)
        know.append(len(legs)-1)
    z=pr.run(t,x,y,legs,step=step,jobs=jobs,validate=False)[:,know]
    h=z[:,:,9].copy()
    if c.h>=0:h[:,-1]=c.h
    dt,bf=n.link(TT,z[:,:,0],z[:,:,1],h,z[:,:,3],z[:,:,4],state=n.SS,bias=150.+c.bias)
    return dt+c.timing-n.BT,bf-n.BF,z
def losses(c,bt,bf):
    a=bt[:,EARLY]/29.
    b=bf[:,:6]/7.
    u=bt[:,6,None]/62.
    choices=dict(time5=[a],time6=[a,u],regular=[a,b[:,EARLY]],all=[a,u,b],joint=[a,b],
                 short=[a[:,:4]],late=[a[:,1:]],skip20=[a[:,[0,2,3,4]]],skip21=[a[:,[0,1,3,4]]],
                 skip22=[a[:,[0,1,2,4]]],first3=[a[:,:3]])
    return np.column_stack(choices[c.fit])
def origins(c,fl):
    a=np.array([starting(c.source,v) for v in fl])
    t,x,y=a.T
    if c.miss:
        x,y,_=G.fwd(*np.broadcast_arrays(x,y,c.bearing,c.miss*1000.))
    return t,x,y
def solve(c,levels=LEVELS,modes=tuple(pr.MODES),seeds=4,step=65.,iters=20,jobs=6,selected=None):
    if selected is None:
        fl,mode,seed=[v.ravel() for v in np.meshgrid(levels,[pr.MODES[q] for q in modes],np.arange(seeds))]
        tags=None
        t,x,y=origins(c,fl)
    else:
        tags=selected.copy().reset_index(drop=True)
        fl,mode,seed,t,x,y=[tags[k].to_numpy() for k in 'fl idx seed t x y'.split()]
    a=np.array([186.,181.,190.,176.,194.,184.])[seed]+np.where(np.isin(mode,[2,3]),4.,0.)
    m=np.array([.825,.767,.84,.735,.78,.845])[seed]
    init=[a,m]
    if c.pivot:init.append(np.array([-3.,2.,-9.,10.,-6.,5.])[seed])
    if c.drift:init.append(np.array([-.03,.01,-.06,.03,-.01,.02])[seed])
    p=np.column_stack(init)
    names,lim,delta=c.param()
    def fun(i,z):
        dt,df,_=fly(t[i],x[i],y[i],fl[i],mode[i],z,c,step,jobs)
        return losses(c,dt,df)
    p,sc,w=optimize(fun,p,lim,delta,iters)
    dt,df,z=fly(t,x,y,fl,mode,p,c,step,jobs)
    fit=losses(c,dt,df)
    assert np.allclose(sq(fit),sc,atol=1.e-6)
    bound=np.column_stack([((abs(v-lo)<1e-6)|(abs(v-hi)<1e-6))&(lo!=hi) for (lo,hi),v in zip(lim,p.T)]).any(1)
    g=dict(source=c.source,fit=c.fit,style=c.style,schedule=c.schedule,fixed=c.fixed,pivot=c.pivot,ratio=c.ratio,
           h=c.h,fl=fl,mode=np.array(NAMES)[mode],seed=seed,south=-z[:,-1,1],lon=z[:,-1,0],t=t,x=x,y=y,
           **dict(zip(names,p.T)),score=sc,bound=bound,flag=z[:,-1,15].astype(int),
           course=np.rad2deg(np.arctan2(z[:,0,3],z[:,0,4]))%360.,
           sc5=sq(dt[:,EARLY]/29.),sc6=dt[:,6]**2/62**2,sf6=sq(df[:,:6]/7.),
           rms5=np.mean(dt[:,EARLY]**2,axis=1)**.5,rf5=np.mean(df[:,EARLY]**2,axis=1)**.5,
           max_m=z[:,:,5].max(1),min_m=z[:,:,5].min(1),km=z[:,6,13],air_km=z[:,6,14])
    for j,label in enumerate(E):
        if j!=4:g['dt'+label]=dt[:,j]
        if j!=6:g['df'+label]=df[:,j]
        g['lon'+label],g['lat'+label],g['gs'+label]=z[:,j,0],z[:,j,1],z[:,j,7]/K
    out=pd.DataFrame(g)
    out['total']=out.sc5+out.sc6+out.sf6
    if tags is not None:return pd.concat([tags.drop(columns=['fl','t','x','y','seed']),out],axis=1)
    out['spread']=out.groupby(['fl','mode']).score.transform('max')-out.groupby(['fl','mode']).score.transform('min')
    return out.sort_values(['flag','score'],kind='stable').drop_duplicates(['fl','mode'])
def main():
    q=[]
    for fit in ['time5','time6','all','joint','regular','short','late','skip20','skip21','skip22']:
        choices=[('mach',0.),('mach',-.035),('tas',0.),('ground',0.)] if fit in ['time5','all'] else [('mach',0.)]
        for style,schedule in choices:
            for fixed in [0.,186.]:
                c=Trial(fit=fit,style=style,schedule=schedule,fixed=fixed)
                opts=['track'] if fixed else (['track','geodesic','magtrack'] if style=='ground' else list(pr.MODES))
                q.append(solve(c,modes=opts))
        print(fit,len(q),flush=True)
    a=pd.concat(q,ignore_index=True)
    save(a,'forward.csv.gz')
    b=a.sort_values(['flag','score']).drop_duplicates(['fit','mode','style','schedule','fixed'])
    save(b,'selection.csv')
    print(b.query("fit in ['time5','all'] and style=='mach' and (mode=='track' or schedule==0)")[['fit','mode','fixed','schedule','fl','angle','mach','south','lon','score','sc5','rms5','df2314','rf5','dt0019','total','bound']].round(4).to_string(index=False))
if __name__=='__main__':main()
