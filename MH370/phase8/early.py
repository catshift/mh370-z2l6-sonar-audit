"""Extend to 18:01:50. Do not count endpoint and smoothed velocities as independent by default."""
from joint_checks import *
from ga_check import refpoints
START=110.257
EARLY=refpoints()[0]
@dataclass(frozen=True)
class Early:
    n:North=North(along=0.,cross=0.,k_sigma=0.,b_sigma=0.)
    shape:str='ramp'  # constant, ramp speed, or slight course change over final gap
    start:str='GA'
    time:float=START
    pos:float=1.5
    ks:float=9.8
    bs:float=1.075
    speed:float=519.406
    bearing:float=289.707
    speed_scale:float=45.
    angle_scale:float=6.
    extra_nm:float=0.
    vmin:float=388.
    change:float=0.  # nonzero forces both speed and angle changes to complete in final seconds
    geo:bool=True
    def limits(self):
        names,lim,h=params(self.n)
        if self.shape in ('ramp','bend'):
            names.append('k_initial');lim.append((self.vmin,555.));h.append(.01)
        if self.shape=='bend':
            names.append('b_delta');lim.append((-25.,25.));h.append(.001)
        return names,lim,h
    def init(self,S,M,R):
        q=starting(S,M,self.n,R)
        if self.shape in ('ramp','bend'):q=np.column_stack([q,np.full(len(S),self.speed)])
        if self.shape=='bend':q=np.column_stack([q,self.bearing-q[:,params(self.n)[0].index('az')]+.3])
        return q
def back(e,x,p,step,jobs):
    n=e.n
    c=n.c
    kw=c.conditions()
    k=p['kt'];v=p.get('k_initial',k);b=p['az'];delta=p.get('b_delta',0.)
    m='geodesic' if e.geo else 'track'
    t=max(e.time,T0-e.change) if e.change else e.time
    legs=[leg(t,b,-k,n.fl0,m,turn=delta,speed2=-v,**kw),leg(e.time,999.,-v,n.fl0,m,**kw)]
    a=x['end']
    z=run(T0,a[:,0],a[:,1],legs,step,jobs,False)
    q=z[:,-1]
    x0,y0=EARLY[e.start]
    az,_,d=GEOD.inv(np.full(len(a),x0),np.full(len(a),y0),q[:,0],q[:,1])
    dx=d/1852*np.cos((az-e.bearing)*R);dy=d/1852*np.sin((az-e.bearing)*R)
    x['maxm']=np.maximum(x['maxm'],z[:,:,5].max(1))
    x['flag']|=q[:,15].astype('i')
    r=[dx/e.pos,dy/e.pos]
    if e.ks:r.append((v-e.speed)/e.ks)
    if e.bs:r.append(difference(track(q)-e.bearing)/e.bs)
    if e.shape in ('ramp','bend') and e.speed_scale:r.append((v-k)/e.speed_scale)
    if e.shape=='bend' and e.angle_scale:r.append(delta/e.angle_scale)
    if e.extra_nm:r.append((q[:,13]/1.852-173.5)/e.extra_nm)
    return np.column_stack(r),q,dx,dy
def evaluate(S,M,e,p,jobs=8,step=80.,step_turn=9.,detail=False):
    n=e.n
    par=dict(zip(e.limits()[0],p.T))
    z,bt,bf,extra=route(S,M,n.c,p,step,jobs)
    r0=resid(n.c,bt,bf,extra,z)
    x=reverse(n,M,z[:,0],par,jobs,step,step_turn)
    dt,df,bc=obs(n,x,par)
    r1=signals(n,dt,df,bc)
    r3,begin,hx,hy=back(e,x,par,step,jobs)
    r2,dx,dy=restrictions(n,x,par)
    if not detail:return np.column_stack([r0,r1,r2,r3])
    w,_,_=calculation(S,M,n,p,jobs,step,step_turn,True)
    w['s_start']=sq(r3);w['s_motion']=sq(r2);w['score']=sq(r0)+sq(r1)+sq(r2)+sq(r3)
    w['flag']=x['flag']|w.flag;w['maxm']=x['maxm']
    w['x02']=begin[:,0];w['y02']=begin[:,1]
    w['s02']=begin[:,7]/KTS;w['b02']=track(begin);w['m02']=begin[:,5]
    w['dm02']=np.hypot(hx,hy);w['dx02']=hx;w['dy02']=hy
    w['km02']=begin[:,9];w['nm4']=begin[:,13]/1.852;w['nm5']=x['end'][:,13]/1.852
    w['ref22']=np.hypot(dx,dy)
    w['dist_turn']=np.hypot(x['tail'][:,0]-x['head'][:,0],x['tail'][:,1]-x['head'][:,1])*60
    for name,v in par.items():w[name]=v
    for key in ('map43','north','GA_line','after'):
        point=REF[key]
        w['nm_'+key]=GEOD.inv(np.full(len(w),point[0]),np.full(len(w),point[1]),w.xR.values,w.yR.values)[2]/1852
    return w
def solveearly(e,lat=(25.,30.,34.,36.,38.,40.),modes=tuple(MODES),seeds=3,iterations=25,step=80.,step_turn=9.,jobs=8,
               profile=False,start=None,debug=False):
    names,lim,h=e.limits()
    if start is None:
        S,M,R=np.meshgrid(np.array(lat,'d'),[MODES[m] for m in modes],np.arange(seeds),indexing='ij')
        S,M,R=[a.ravel() for a in (S,M,R)]
        p=e.init(S,M,R)
    else:
        S=start.south.to_numpy(float)
        M=start['mode'].map(MODES).to_numpy(int)
        R=np.arange(len(S))
        p=start[names].to_numpy(float)
    if not profile:
        lim=lim+[(22.,41.)];h=h+[1.e-4];p=np.column_stack([p,S])
    def fn(i,p):
        lat,pp=(S[i],p) if profile else (p[:,-1],p[:,:-1])
        return evaluate(lat,M[i],e,pp,jobs,step,step_turn)
    p,score,w=optimize(fn,p,lim,h,iterations,debug=debug)
    lat,pp=(S,p) if profile else (p[:,-1],p[:,:-1])
    q=evaluate(lat,M,e,pp,jobs,step,step_turn,True)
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
def print_short(q):
    keys='case mode south lon mach turn score s_start s_south s_north s_motion utc s02 b02 kt az detour loss maxm nm4 nm_GA_line nm_north T_time call1 c2 near'.split()
    print(q[[k for k in keys if k in q]].round(3).to_string(index=False),flush=True)
def baseline(key,**kw):
    n=replace(menu()[key],along=0.,cross=0.,b_sigma=0.,k_sigma=0.)
    return Early(n,**kw)
if __name__=='__main__':
    start=time.time()
    for key in ('base','shift','shift_adjust','slow','late_mix_adjust'):
        for shape in ('fixed','ramp','bend'):
            q=solveearly(baseline(key,shape=shape),modes=['geodesic','track','heading'])
            z=best(q).head(1).copy()
            z['case']=key+'_'+shape
            print_short(z)
    print(time.time()-start)
