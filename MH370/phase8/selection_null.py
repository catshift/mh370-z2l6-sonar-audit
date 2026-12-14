"""Conditional false-improvement simulation. One true geodesic, 5 opportunities for one adjustment.
Keep one set of measured priors unchanged and regenerate only the 17 satellite data groups.
"""
from predictive import *
import argparse
def spec(sc):
    return pd.read_csv(ROOT/'early_best.csv').set_index('case').loc[('shift' if sc=='shift' else 'base')+'_ramp']
class Problem:
    def __init__(self,sc,rule,step=80.,jobs=5):
        e=design(sc,'2314',rule)
        self.sc=sc;self.e=e;self.rule=rule;self.step=step;self.jobs=jobs
        v=spec(sc)
        keys,lim,h=e.limits()
        self.keys=keys+['south'];self.lim=lim+[(22.,41.)];self.h=h+[.0001]
        self.p=np.array([v[k] if k in v and not pd.isna(v[k]) else 0. for k in self.keys])
        self.r=self.fun(self.p[None])[0]
        assert len(self.r)==(26 if sc=='shift' else 25)
    def fun(self,p):
        return evaluate(p[:,-1],np.full(len(p),MODES['geodesic']),self.e,p[:,:-1],self.jobs,self.step)
    def jac(self):
        M=np.diag(self.h)
        return (self.fun(self.p+M)-self.fun(self.p-M)).T/(2*np.array(self.h))
    def mat(self):
        A=self.jac()
        Q=np.linalg.qr(A/np.linalg.norm(A,axis=0),mode='reduced')[0]
        return Q
    def fit(self,q,start=None,nit=19):
        def fn(i,p):return self.fun(p)-q[i]
        init=np.tile(self.p,(len(q),1))
        if start is not None:
            for j,name in enumerate(self.keys):
                if name in start:init[:,j]=start[name]
        p,score,d=optimize(fn,init,self.lim,self.h,nit)
        actual=self.fun(p)-q
        assert np.allclose(sq(actual),score)
        boundary=np.any([((abs(v-a)<1.e-5)|(abs(v-b)<1.e-5)) for v,(a,b) in zip(p.T,self.lim)],axis=0)
        # Climate grid validity cannot be deduced from a small score.
        z=evaluate(p[:,-1],np.full(len(p),4),self.e,p[:,:-1],self.jobs,self.step,detail=True)
        return pd.DataFrame(dict(zip(self.keys,p.T))|dict(score=score,bound=boundary,flag=z.flag))
def noise(n,k,sc,rng):
    r=rng.standard_normal((n,17))
    if k=='common': # 50% common BFO variance; total variance held fixed
        channels=[5,6,7,8,9,15,16]
        r[:,channels]=(r[:,channels]+rng.standard_normal((n,1)))/np.sqrt(2.)
    if k=='compact':
        r[:,[0,1,2,3,4,11,12,13,14]]*=.7
    if k=='wider':
        r[:,[0,1,2,3,4,11,12,13,14]]*=1.3
    if k=='heavy':r=rng.standard_t(5,(n,17))*np.sqrt(3./5)
    if k=='drift':
        channels=[15,16,5,6,7,8,9]
        for j in range(1,len(channels)):
            r[:,channels[j]]=.65*r[:,channels[j-1]]+np.sqrt(1.-.65**2)*r[:,channels[j]]
    return r
def draw(b,n,k,rng):
    q=np.zeros((n,len(b.r)))
    q[:,:17]=b.r[None,:17]+noise(n,k,b.sc,rng)
    return q
def linear(n=150000):
    rows=[];cor=[]
    for scenario in ['straight','shift']:
        B=[Problem(scenario,k) for k in FLEX]
        base=B[0]
        Q=base.mat()
        axes=[]
        for b in B[1:11]:
            j=3
            v=b.jac()[:,j]
            direction=v-Q@(Q.T@v)
            axes.append(direction/np.linalg.norm(direction))
        U=np.stack(axes,axis=1)
        assert np.max(abs(np.transpose(Q)@U))<1.e-5
        # Speed and turn directions are correlated, so combine pairs by orthogonal projection.
        corr=(U[:,:5]*U[:,5:]).sum(0)
        T=U.T@U
        for i,name in enumerate(FLEX[1:11]):
            cor.append(dict(scenario=scenario,rule=name,**dict(zip(FLEX[1:11],T[i]))))
        rng=np.random.default_rng(52926)
        for kind in ['unit','common','drift','compact','wider','heavy']:
            Y=np.concatenate([np.zeros((1,len(base.r))),draw(base,n,kind,rng)])-base.r
            proj=Y@U
            u=proj[:,:5];v=proj[:,5:]
            A=u*u;V=v*v;D=A+(v-u*corr)**2/(1.-corr**2)
            for name,r in [('angle1',A[:,1]),('angle',A.max(1)),('speed',V.max(1)),('both',D.max(1))]:
                z=r[0];sim=r[1:]
                rows.append(dict(scenario=scenario,kind=kind,rule=name,observed=z,N=n,
                    as_good=int((sim>=z).sum()),ratio=(1+(sim>=z).sum())/(n+1),
                    mean=sim.mean(),p50=np.median(sim),p90=np.quantile(sim,.90),p95=np.quantile(sim,.95)))
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'null_local.csv',index=False,float_format='%.7f')
    pd.DataFrame(cor).to_csv(ROOT/'null_dependencies.csv',index=False,float_format='%.6f')
    print(a[a.kind=='unit'].round(4).to_string(index=False),flush=True)
def simulation(sc='shift',n=1600,chunk=200,variant='unit'):
    st=time.time()
    B=[Problem(sc,k) for k in FLEX[:6]]
    cache=CACHE/'sims';cache.mkdir(exist_ok=True)
    code=hashlib.sha256((digest()+str(B[0].e)).encode()+(ROOT/'early.py').read_bytes()
                        +(ROOT/'selection_null.py').read_bytes()).hexdigest()[:12]
    rng=np.random.default_rng(71001)
    Q=draw(B[0],n,variant,rng)
    Q=np.vstack([np.zeros((1,Q.shape[1])),Q])
    res=[]
    for ix in range(0,n+1,chunk):
        file=cache/f'{code}_{sc}{variant}_{n}_{chunk}_{ix}.csv'
        if file.exists():c=pd.read_csv(file)
        else:
            q=Q[ix:ix+chunk]
            a=B[0].fit(q)
            dfs=[]
            for i,b in enumerate(B):
                v=a.copy() if not i else b.fit(q,a)
                v['rule']=b.rule
                v['id']=ix+np.arange(len(a))
                v['improvement']=a.score-v.score
                dfs.append(v)
            c=pd.concat(dfs,ignore_index=True)
            c.to_csv(file.with_suffix('.tmp'),index=False)
            file.with_suffix('.tmp').replace(file)
        res.append(c)
        print(sc,variant,ix,round(time.time()-st,1),flush=True)
    a=pd.concat(res,ignore_index=True)
    a.to_csv(ROOT/f'null_{sc}_{variant}.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    print(a.flag.value_counts().to_dict(),a[a.id==0][['rule','south','mach','score','improvement']].round(4).to_dict('records'))
    assert (a.flag==0).all()
    for q in [a[a.rule=='angle1'],a.sort_values('score').drop_duplicates('id')]:
        actual=q[q.id==0].iloc[0]
        s=q[q.id>0]
        print(actual.rule,actual.improvement,(s.improvement>=actual.improvement).sum(),len(s),s.bound.mean(),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--test',default='shift');ap.add_argument('--n',type=int,default=1800)
    ap.add_argument('--variant',default='unit');ap.add_argument('--linear',action='store_true')
    opt=ap.parse_args()
    if opt.linear:linear()
    else:simulation(opt.test,opt.n,variant=opt.variant)
