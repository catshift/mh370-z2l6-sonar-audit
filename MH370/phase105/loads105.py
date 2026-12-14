"""Apply convex impulse bounds to the reconstructed recovery class. Coordinates east,north,up."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from reassign105 import *
import capped83 as dual
import check83 as check
def state(q):
    xy=np.array([q.arc7_lon.values,q.arc7_lat.values])
    fl=q.fl.values;track=q.track.values;level=q.recover_fl.values
    recover=(q.kind.values=='b')
    vel=fly(ph.T1,pressure(fl),xy,q.mach.values,bearing(track))
    # The published endpoint routine displaces over 45 s at recovery level, Mach .8, original track.
    uv=fly(ph.T1,pressure(level),xy,.8,bearing(track))
    fixed=xy+45.*ph.rates(xy,uv)*recover
    z=level*15./16.
    wind=met(ph.T1,pressure(z),fixed)
    # Use separate scalar times for the two classes.
    wind[:,recover]=met(ph.T1+45,pressure(z[recover]),fixed[:,recover])
    tas=123.5/np.sqrt(hpa(z)/1013.25*288.15/wind[2])
    glide_v=velocity(tas,bearing(track+q.turn.values),wind)
    down=tas/q.ld.values
    # Diagnostic on the full-height, straight first glide layer.
    _,f_later=ph.sat.link(ph.T2,*(xy+ph.D*ph.rates(xy,glide_v)),fl*.03048-.001*down*ph.D,*glide_v,-down)
    h=fl*.03048
    t1,f1,*_,k1=ph.sat.link(ph.T1,*xy,h,*vel,details=True)
    d1=(f1-182)/k1
    p2=xy+ph.D*ph.rates(xy,vel)
    d2=d1+50.
    for _ in range(5):
        h2=h-.0005*ph.D*(d1+d2)
        t2,f2,*_,k2=ph.sat.link(ph.T2,*p2,h2,*vel,details=True)
        d2=(f2+2)/k2
    start=np.vstack([vel,-d1]).T
    finish=np.vstack([glide_v,-down]).T
    disp=np.vstack([uv*45,(level-fl)*30.48]).T
    m=np.stack([dual.moments(a,b,d,-w,ph.D,45.) for a,b,d,w in zip(start,finish,disp,d2)])
    h=q[['kind','source_row','turn','fl','recover_fl']].copy()
    h['sink1']=d1;h['sink2']=d2;h['r29']=t1-18400;h['r37']=t2-18380
    h['glide37']=np.where(~recover,f_later,np.nan)
    h['min_speed']=np.where(recover,np.maximum.reduce([np.linalg.norm(x,axis=1) for x in [start,finish,disp/45]]),np.nan)
    return h,m,start
def select(M,k):
    # Greedy coverage in moment space. A suboptimal dual still supplies a valid lower bound.
    take=[np.argmin(np.sum((M-M.mean(axis=0))**2,axis=1))]
    d=np.full(len(M),np.inf)
    for _ in range(k-1):
        d=np.minimum(d,np.sum((M-M[take[-1]])**2,axis=1))
        take.append(int(np.argmax(d)))
    return take
def coefficients(d,h,S):
    # Independent verification on each basis direction. The functional is affine in m and v.
    def check0(m,v):return check.metric(d,h,m,v,S)
    n,x,y=check0(np.zeros(7),np.zeros(3))
    a=np.array([check0(u[:7],u[7:])[0]-n for u in np.eye(10)])
    return a,n,x,y
def bank(m,start,count):
    r=ph.D/45
    chosen=select(np.column_stack([m,start/(45*9.80665)]),count)
    store=[];table=[]
    for j,idx in enumerate(chosen):
        p=m[idx];v=start[idx]
        d0=dual.certificate(p,r)
        for S in (0.,270.,300.,330.):
            if S:
                d,h=dual.support(p,d0,r,v,45.,S)
            else:d,h=d0,np.zeros((11,3))
            a,n,x,y=coefficients(d,h,S)
            val=a@np.r_[p,v]+n
            assert np.isfinite(val)
            assert abs(val-check.metric(d,h,p,v,S)[0])<1.e-7
            assert dual.check(p,d,h,r,v,45.,S)<=val+1.e-6
            table.append(np.r_[S,a,n,x,y])
            store.append(dict(id=j,source=int(idx),S=int(S),d=d.tolist(),h=h.tolist()))
    return pd.DataFrame(table,columns=['speed']+['m'+str(i) for i in range(7)]+['v0','v1','v2','const','vel','pos']),store
def apply(a,m,v):
    return np.column_stack((m,v))@a.iloc[:,1:11].to_numpy().T+a['const'].to_numpy()
def evaluate(df,m,v):
    result={}
    for S in (0,270,300,330):
        a=df[(df.speed==0)|(df.speed==S)]
        z=apply(a,m,v)
        result['raw'+str(S)]=z.max(axis=1)
        result['loose'+str(S)]=(z-(a.vel+a.pos).values).max(axis=1)
    return result
def run(count=48):
    q=aligned();h,m,start=state(q)
    b=q.kind.values=='b'
    a,bank0=bank(m[b],start[b],count)
    a.to_csv(P105/'coefficients.csv',index=False,float_format='%.15g')
    (P105/'dual.json').write_text(json.dumps(bank0,separators=(',',':'))+'\n')
    for col,v in evaluate(a,m[b],start[b]).items():h.loc[b,col]=v
    for j,v in enumerate(m.T):h.loc[b,'m'+str(j)]=v[b]
    for j,v in enumerate(start.T):h.loc[b,'v'+str(j)]=v[b]
    h.to_csv(P105/'states.csv.gz',index=False,float_format='%.15g',compression=dict(method='gzip',mtime=0))
    print('full glide predicted BFO 37',h.loc[~b,'glide37'].describe().round(3).to_dict())
    print('recovery speed min',h.min_speed.describe().round(2).to_dict())
    print(h[['raw0','raw270','raw300','raw330','loose300']].describe().round(4))
    print('max discrepancy to phase83 first five')
    for i,z in enumerate(ph.Z):
        j=np.argmin(abs(q.arc7_lat-z['arc7_lat']))
        print(i+1,j,h.loc[j,['raw0','raw300','loose300']].values)
    rows=[]
    for t in targets.itertuples():
        w=normalize(blockcontrib(q,t.block_si,t.block_di,r=4))
        for S in (0,270,300,330):
            z=h['raw'+str(S)].values
            l=h['loose'+str(S)].values
            for g in (2,2.5,3.):
                rows.append(dict(rank=t.rank,S=S,threshold=g,recovery=w@b,speed_conflict=w@(h.min_speed.values>S) if S else 0.,
                        weight=w@(z>=g),relaxed=w@(l>=g),mean_lower=np.nansum(w*z)/np.sum(w[b]),
                        mean_loose=np.nansum(w*l)/np.sum(w[b]),mean_sink1=w@h.sink1.values,mean_sink2=w@h.sink2.values))
    d=pd.DataFrame(rows)
    d.to_csv(P105/'limits.csv',index=False,float_format='%.12g')
    print(d.query('S==300 and threshold==2.5').round(4).to_string(index=False))
if __name__=='__main__':run()
