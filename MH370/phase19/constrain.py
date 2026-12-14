"""Profile the reported line of sight in the saved family. No hard search box."""
from dataclasses import dataclass, replace
from hashlib import sha256
import time
from replay import *
from fit import optimize, sq
@dataclass(frozen=True)
class Sight:
    t:float=3337.18
    x:float=94.12879
    y:float=5.36613
    xa:float=94.21238
    ya:float=5.35385
    alt:float=HREF
    def take(self,i):
        return self
    def project(self,z):
        k=z[:,9]/self.alt
        return z[:,0]-(self.xa-self.x)*k,z[:,1]-(self.ya-self.y)*k
    def vector(self,z,dx=0.,dy=0.):
        a,b=self.project(z)
        az,_,d=G.inv(*np.broadcast_arrays(self.x+dx,self.y+dy,a,b))
        return np.column_stack([d*.001*np.sin(np.deg2rad(az)),d*.001*np.cos(np.deg2rad(az))])
BASE=Sight()
def residual(h,S,M,p,jobs=8,step=80.,turnstep=9.,sight=BASE,dx=0.,dy=0.,save=False):
    e=h.e;n=e.n;c=n.c
    us,bt,bf,z,t,P=cr.segment(S,M,h,p,step,jobs)
    r0=cr.resid(c,bt,bf,P,us)
    x=no.reverse(n,M,us[:,0],P,jobs,step,turnstep,record=True)
    dt,df,bc=no.obs(n,x,P)
    r1=no.signals(n,dt,df,bc)
    r3,begin,hx,hy=cr.back(e,x,P,step,jobs)
    r2,_,_=no.restrictions(n,x,P)
    if n.rate:x['requested_rate']=P.get('descent',np.full(len(S),n.rate))
    pieces=[r0,r1,r2,r3]
    if h.fuel:
        slack,kg,gap,vmax,vmin=cr.proxy(h,x,z,t)
        pieces.extend([(slack/h.fuel)[:,None],(gap/.01)[:,None]])
    a=query(h,M,P,x,t=sight.t,step=step,turnstep=turnstep,jobs=jobs)
    rv=np.column_stack(pieces)
    delta=sight.vector(a,dx,dy)
    if not save:return rv,delta
    q=cr.calc(S,M,h,p,jobs,step,turnstep,detail=True)[0]
    assert np.allclose(q.score.to_numpy(),sq(rv),rtol=1.e-11,atol=1.e-7)
    q['x55'],q['y55'],q['km55'],q['az55'],q['gs55']=a[:,0],a[:,1],a[:,9],no.track(a),a[:,7]/pr.KTS
    q['px'],q['py']=sight.project(a)
    q['dx'],q['dy']=delta.T
    q['miss']=np.sqrt(sq(delta))
    q['flag']=q.flag|a[:,15].astype(int)
    q['along_nm']=hx;q['cross_nm']=hy
    for j in range(8): q['dt'+str(j)]=dt[:,j];q['df'+str(j)]=df[:,j]
    return q
def profile(h,a,sigma=1.,iters=31,step=80.,turnstep=9.,sight=BASE,dx=0.,dy=0.,free=False,
            jobs=8,central=False,penalty=None):
    S,M,p=unpack(a,h)
    dx,dy,sd=np.broadcast_arrays(dx,dy,np.asarray(sigma)+np.zeros(len(a)))
    assert np.isfinite(p).all()
    names,limits,inc=h.limits()
    if free:
        limits=limits+[(22.,41.)];inc=inc+[.0001];p=np.column_stack([p,S])
    def fn(i,V):
        lat,par=(V[:,-1],V[:,:-1]) if free else (S[i],V)
        r,u=residual(h,lat,M[i],par,jobs,step,turnstep,sight.take(i),dx[i],dy[i])
        q=np.column_stack([r,u/sd[i,None]])
        if penalty is not None:q=np.column_stack([q,penalty(par,lat,h)])
        return q
    p,sc,damp=optimize(fn,p,limits,inc,iterations=iters,central=central)
    lat,par=(p[:,-1],p[:,:-1]) if free else (S,p)
    q=residual(h,lat,M,par,jobs,step,turnstep,sight,dx,dy,True)
    q['sigma']=sd;q['combined']=q.score+(q.miss/sd)**2
    if penalty is not None:q['combined']+=sq(penalty(par,lat,h))
    assert np.allclose(q.combined,sc)
    q['boundary']=np.any(np.min(abs(p[:,:,None]-np.asarray(limits)[None,:,:]),axis=2)<2.e-5,axis=1)
    q['damp']=damp
    for k in KEYS+['case']:
        if k in a:q[k]=a[k].to_numpy()
    q['pre_score']=a.score.to_numpy()
    return q
def project_saved(a,h,sight=BASE):
    S,M,p=unpack(a,h)
    return residual(h,S,M,p,sight=sight,save=True)
def reconstruct():
    start=roll.initial(model(350.,'normal','both1',0.,'last',2110))
    h=model(350.,'normal','both1',0.,'last',2110)
    fresh=cr.fit(h,iterations=23,jobs=8,profile=True,start=start)
    old=pd.read_csv(roll.ROOT/'roll_last.csv.gz')
    old=old[(old.fl==350.)&(old.phase=='normal')&(old.family=='both1')&(old.slow==0.)&(old.stamp==2110)]
    x=fresh.merge(old,on=['south','mode'],suffixes=('','_old'),validate='one_to_one')
    assert len(x)==195
    for k in ('score','lon','mach','turn','change','slack','tm','delay_0019'):
        assert (x[k]-x[k+'_old']).abs().max()<1.e-6,k
    q=project_saved(x,h)
    q['case']=x.case
    q['score_err']=x.score-x.score_old
    q['lon_err']=x.lon-x.lon_old
    q['score_old']=x.score_old
    q['predicted_delay']=q.delay0019
    q['held_loss']=(q.delay0019/62)**2
    csv(q,'rebuilt.csv.gz','%.11g')
    print(q.nsmallest(4,'miss')[['case','south','mode','score','x55','y55','px','py','miss','predicted_delay']].to_string(index=False))
    print('Max score error',q.score_err.abs().max(),flush=True)

def run(hold,sigma=1.,limit=0):
    t0=time.monotonic()
    start=data(hold)
    parts=[]
    source=b''.join(p.read_bytes() for p in [Path(__file__),HERE/'replay.py',roll.ROOT/'cruise.py',roll.ROOT/'north.py',roll.ROOT/'fly.cpp'])
    folder=CACHE/'impose'
    folder.mkdir(exist_ok=True)
    for i,(k,a) in enumerate(start.groupby(KEYS,sort=False)):
        if limit and i>=limit:break
        h=model(*k)
        key=sha256(source+str((h,sigma)).encode()+a[['case','score']].to_csv(index=False).encode()).hexdigest()[:24]
        f=folder/f'{key}.csv'
        if not f.exists():
            q=profile(h,a,sigma)
            q.to_csv(f.with_suffix('.tmp'),index=False,float_format='%.11g')
            f.with_suffix('.tmp').replace(f)
        q=pd.read_csv(f)
        parts.append(q)
        if i%10==0:print(hold,i,k,round(q.combined.min(),3),round(time.monotonic()-t0,1),flush=True)
    if limit:return
    allq=pd.concat(parts,ignore_index=True)
    assert len(allq)==len(start) and allq.case.is_unique
    cols='case south mode fl phase slow family stamp hold sigma combined miss score pre_score lon x55 y55 km55 az55 gs55 turn change angle mach slack tm kt az detour k_initial descent loss delay0019 flag boundary'.split()
    call=f'imposed_{hold}_{sigma:g}'
    allq.to_csv(CACHE/(call+'.csv.gz'),index=False,compression=dict(method='gzip',mtime=0))
    csv(allq[cols],call+'.csv.gz')
    print(allq.sort_values('combined').groupby('family').head(1)[cols[:20]].to_string(index=False))
if __name__=='__main__':
    if len(sys.argv)==1:reconstruct()
    else:run(sys.argv[1],*([float(sys.argv[2])] if len(sys.argv)>2 else []),*([int(sys.argv[3])] if len(sys.argv)>3 else []))
