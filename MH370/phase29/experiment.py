"""Full nonlinear refits to simulated SATCOM records at a fixed optical location, no surrogate."""
from pathlib import Path
import sys
OUTDIR=Path(__file__).resolve().parent
sys.path.insert(0,str(OUTDIR.parent/'phase28'))
from onward import *
from hashlib import sha256
import time
PIVOTS=[0,2010,2110,2210,2255,2340]
HGRID=LEVELS[LEVELS<=400.]
CACHE29=OUTDIR/'.cache'
CACHE29.mkdir(exist_ok=True)
N=1024
SEED=3700314
FAMILIES=[('base','iid'),('change_2110','iid'),('base','shared'),('change_2110','shared')]
def cfg(stamp):return Trial(fit='all',pivot=(stamp//100-18)*3600+stamp%100*60 if stamp else 0.)
def inputs():
    q=pd.read_csv(WORK/'robust.csv.gz')
    return q[q['mode']=='track'].set_index(['scenario','fl']).sort_index()
REF=inputs()
def put(df,f,fmt='%.10g'):write(df,str(OUTDIR/f),fmt)
def residual(p,c,t,x,y,level,step=45.,jobs=7,details=False):
    mode=np.zeros(len(p),int)
    dt,df,z=fly(t,x,y,level,mode,p,c,step,jobs)
    a=losses(c,dt,df)
    return (a,z) if details else a
def truth(label):
    f=REF.loc[label].sort_values('score').iloc[0]
    fl=np.array([f.name])
    c=cfg(0 if label=='base' else 2110)
    r=f[c.param()[0]].to_numpy(float)[None,:]
    a,z=residual(r,c,*origins(c,fl),fl,step=15.,details=True)
    assert abs(sq(a)[0]-f.score)<.01
    return a[0],-z[0,-1,1],z[0,-1,0]
def draws(label,kind):
    location,south,lon=truth(label)
    # Matched random numbers across the two synthetic truths. First row is the actual data.
    a=np.random.default_rng(SEED).standard_normal((N,14))
    e=a[:,:12].copy()
    if kind=='shared':
        e[:,:6]+=a[:,12,None]*15./np.array([29.]*5+[62.])
        e[:,6:]+=a[:,13,None]*5./7.
    return np.vstack([np.zeros(12),location+e]),south,lon
def estimate(obs,stamp,seeds=2,step=90.,iters=14,allstarts=False):
    c=cfg(stamp)
    label='base' if not stamp else f'change_{stamp}'
    par,lim,inc=c.param()
    f=REF.loc[label].loc[HGRID].copy()
    r=f[par].to_numpy(float)
    alt=REF.loc['base'].loc[HGRID][['angle','mach']].to_numpy(float)
    if stamp:
        alt=np.column_stack([alt,np.zeros(len(alt))])
        # If the two starts coincide, initialize the second from the low-M branch.
        use=abs(r[:,2])<1.5
        alt[use]=[185.,.765,-6.]
    else:
        alt[:]=[181.,.77]
    initial=[r,alt]
    for ang,sp,change in [(183,.79,6.),(189.,.85,-11.),(175.,.74,11.),(190.,.735,-8.)]:
        initial.append(np.tile(([ang,sp,change] if stamp else [ang,sp]),(len(r),1)))
    initial=np.stack(initial[:seeds])
    idx,seed,j=[v.ravel() for v in np.meshgrid(np.arange(len(obs)),np.arange(seeds),np.arange(len(HGRID)),indexing='ij')]
    p=initial[seed,j]
    level=HGRID[j]
    t,x,y=[v[j] for v in origins(c,HGRID)]
    def fun(i,z):
        y0=residual(z,c,t[i],x[i],y[i],level[i],step=step)
        return y0-obs[idx[i]]
    fitted,score,damp=optimize(fun,p,lim,inc,iters)
    sel=np.arange(len(obs))*seeds*len(HGRID)+np.argmin(score.reshape(len(obs),-1),axis=1)
    v=fitted[sel]
    raw,z=residual(v,c,t[sel],x[sel],y[sel],level[sel],step=step,details=True)
    assert np.allclose(sq(raw-obs),score[sel],atol=.00001) and not z[:,-1,15].any()
    gain=score.reshape(len(obs),seeds,-1).min(2)
    return pd.DataFrame(dict(score=score[sel],angle=v[:,0],mach=v[:,1],turn=v[:,2] if stamp else 0.,
         alt=level[sel],seed=seed[sel],south=-z[:,-1,1],lon=z[:,-1,0],pivot=stamp,
         delta_start=gain[:,0]-score[sel],best2=gain[:,:2].min(1)))
def evaluate(obs,**kwargs):
    allfits=[]
    for stamp in PIVOTS:
        q=estimate(obs,stamp,**kwargs)
        allfits.append(q)
    q=allfits[0]
    a=pd.concat(allfits).sort_values('score',kind='stable')
    best=a[~a.index.duplicated()].sort_index()
    b=q.add_prefix('null_').join(best)
    b['gain']=q.score-best.score
    b['jump']=km(q[['lon','south']].to_numpy(),best[['lon','south']].to_numpy())
    b['shift']=q.south-best.south
    b['best2_gain']=q.best2-pd.concat(allfits).groupby(level=0).best2.min()
    return b,pd.concat(allfits).rename_axis('pos').reset_index()
def process(limit=0):
    key=sha256(b''.join(p.read_bytes() for p in [Path(__file__),WORK/'onward.py',WORK/'rhumb.py',pr.ROOT/'fit.py',pr.ROOT/'fly.cpp',WORK/'robust.csv.gz'])).hexdigest()[:16]
    print('run',key,flush=True)
    start=time.monotonic()
    allrows=[]
    for lb,err in FAMILIES:
        a,y,x=draws(lb,err)
        data=[]
        for i in range(0,len(a),64):
            if limit and i>=limit: return
            pos=slice(i,min(len(a),i+(64 if not limit else min(64,limit))))
            path=CACHE29/f'{key}_{lb}_{err}_{i}.csv.gz'
            if not path.exists():
                b,r=evaluate(a[pos])
                b['id']=np.arange(i,i+len(b))
                b['km_error']=km([x,y],b[['lon','south']].to_numpy())
                b['null_error']=km([x,y],b[['null_lon','null_south']].to_numpy())
                if i==0:print(b.loc[0,['gain','pivot','turn','jump']],flush=True)
                if limit and limit<64:print(b.describe().round(2),flush=True);return
                tmp=path.with_suffix('.tmp.gz')
                b.to_csv(tmp,index=False)
                tmp.replace(path)
            b=pd.read_csv(path)
            assert np.array_equal(b.id,np.arange(len(b))+i)
            data.append(b.assign(truth=lb,error=err))
            if i%128==0:print(lb,err,i,len(b),round(time.monotonic()-start,1),flush=True)
        allrows.append(pd.concat(data,ignore_index=True))
    v=pd.concat(allrows,ignore_index=True)
    put(v,'draws.csv.gz')
    verify(v)
def verify(v):
    rows=[]
    for (label,err),a in v.groupby(['truth','error']):
        ids=np.r_[0,np.arange(1,N+1,53),a.nlargest(2,'delta_start').id.to_numpy()]
        ids=np.unique(ids)
        obs=draws(label,err)[0][ids]
        fine,r=evaluate(obs,seeds=6,step=25.,iters=28)
        base=a.set_index('id').loc[ids]
        g=fine.assign(truth=label,error=err,id=ids,coarse=base.gain.to_numpy(),
                  diff=fine.gain.to_numpy()-base.gain.to_numpy(),wrong=fine['pivot'].to_numpy()!=base['pivot'].to_numpy(),
                  km_move=km(fine[['lon','south']].to_numpy(),base[['lon','south']].to_numpy()))
        rows.append(g)
    h=pd.concat(rows,ignore_index=True)
    put(h,'validation.csv')
    print(h[['diff','km_move']].abs().quantile([.5,.9,.95,1.]))
if __name__=='__main__':
    if 'verify' in sys.argv:verify(pd.read_csv(OUTDIR/'draws.csv.gz'))
    else:process(int(sys.argv[1]) if len(sys.argv)>1 else 0)
