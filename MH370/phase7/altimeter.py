"""Local altimeter interpolation, with an exact leave-one-track-out solution."""
import os
os.environ['OPENBLAS_NUM_THREADS']='5'
os.environ['MKL_NUM_THREADS']='5'
from extended import *
from registration import xy
from scipy.spatial.distance import cdist
import scipy.linalg as la
from scipy.linalg.lapack import dpotri
from scipy.linalg.blas import dsymv
import sys,itertools
SIG=0.1
PARAMS=list(itertools.product(('SE','M32'),(40,65,90,125),(4,9,16)))
def key(kernel,L,T):return f'{kernel}_{L}_{T}'
def observations():
    q=pd.read_csv(ROOT/'extended.csv.gz').query('ok').copy()
    q=q.sort_values(['track','day'])
    q['x'],q['y']=xy(q.lon,q.lat)
    d=np.hypot(q.x.diff(),q.y.diff())
    a=np.where(q.track==q.track.shift(),d,0.)
    q['segment']=np.floor(pd.Series(a,index=q.index).groupby(q.track).cumsum()/25).astype(int)
    b=q.groupby(['sat','track','segment'],as_index=False).agg(day=('day','mean'),lat=('lat','mean'),lon=('lon','mean'),
           x=('x','mean'),y=('y','mean'),ssh=('ssh','mean'),n=('ssh','size'),sigma=('ssh','std'))
    b=b[b.n>=2].reset_index(drop=True)
    b['valid']=b.day.between((19*60+29)/86400.,15+4/24)&b.lon.between(87.5,96.5)&b.lat.between(-39,-32)
    u,v=xy(92.8,-35.6)
    b['east_km']=np.hypot(b.x-u,b.y-v)
    b.to_csv(ROOT/'altimeter_bins.csv',index=False,float_format='%.10g')
    return b
def skernel(r,kind):
    if kind=='SE':return np.exp(-.5*r**2)
    if kind=='M32':
        u=np.sqrt(3)*r
        return (1+u)*np.exp(-u)
    raise ValueError(kind)
def covariance(a,b,k,L,T):
    d=cdist(a[['x','y']],b[['x','y']])
    t=cdist(a[['day']],b[['day']])
    return SIG**2*skernel(d/L,k)*np.exp(-.5*(t/T)**2)
def matrix(q,k,L,T,noise=.025,orbit=.02):
    # Block generation avoids multiple full-size temporaries.
    n=len(q)
    codes=pd.factorize(q.track)[0]
    cov=np.empty((n,n),float,order='F')
    for i in range(0,n,480):
        block=q.iloc[i:i+480]
        z=covariance(q,block,k,L,T)
        cov[:,i:i+len(block)]=z+(codes[:,None]==codes[None,i:i+len(block)])*orbit**2
    cov.flat[::n+1]+=noise**2
    return cov
def inverse(c):
    h=la.cholesky(c,lower=False,overwrite_a=True,check_finite=False)
    p,info=dpotri(h,lower=0,overwrite_c=1)
    assert not info
    return p
def loo(q,conf,test=False):
    c=matrix(q,*conf)
    if test:cc=c.copy()
    p=inverse(c)
    z=q.ssh.to_numpy()
    alpha=dsymv(1.,p,z,lower=0)
    pred=np.zeros(len(q))
    for _,i in q.groupby('track').indices.items():
        # Conditional mean of the full withheld pass, including points outside the scoring box.
        err=la.solve(p[np.ix_(i,i)],alpha[i],assume_a='pos',lower=False,check_finite=False)
        pred[i]=z[i]-err
        if test:
            j=np.setdiff1d(np.arange(len(q)),i)
            other=cc[np.ix_(i,j)]@la.solve(cc[np.ix_(j,j)],z[j],assume_a='pos')
            assert np.max(abs(pred[i]-other))<1.e-10
    return pred
def direct(q,t,conf,noise=.025,orbit=.02):
    c=matrix(q,*conf,noise=noise,orbit=orbit)
    alpha=la.solve(c,q.ssh.to_numpy(),assume_a='pos',lower=False,overwrite_a=True,check_finite=False)
    z=[covariance(t.iloc[i:i+400],q,*conf)@alpha for i in range(0,len(t),400)]
    return np.concatenate(z)
def scores(q,p,conf,hold='track'):
    r=[]
    f=q.assign(pred=p)
    for track,g in f[f.valid].groupby('track'):
        if len(g)<5:continue
        a,b=g.ssh.to_numpy(),g.pred.to_numpy()
        v=b-a
        def centered(x):return abs(x-np.median(x)).mean()
        r.append(dict(key=key(*conf),kernel=conf[0],length=conf[1],days=conf[2],hold=hold,track=track,
                sat=g.sat.iloc[0],day=g.day.mean(),n=len(g),east=g.east_km.min(),raw=abs(v).mean(),
                bias=np.median(v),mae=centered(v),control=centered(a),rmse=np.sqrt(np.mean((v-np.median(v))**2)),
                corr=np.corrcoef(a,b)[0,1]))
    return pd.DataFrame(r)
def experiment(q,fold='all',params=PARAMS):
    d=q if fold=='all' else q[q.sat!=fold].reset_index(drop=True)
    target=q[q.sat==fold].reset_index(drop=True)
    folder=CACHE/'gp'/fold;folder.mkdir(exist_ok=True,parents=True)
    print('track holdout',fold,len(d),d.track.nunique(),flush=True)
    records=[];t=time.perf_counter()
    for conf in params:
        path=folder/(key(*conf)+'.npy')
        if path.exists():p=np.load(path)
        else:
            p=loo(d,conf)
            np.save(path,p)
        assert p.shape==(len(d),) and np.isfinite(p).all()
        a=scores(d,p,conf)
        records.append(a)
        print(key(*conf),len(a),round(a.mae.mean(),5),round(a['corr'].mean(),3),round(time.perf_counter()-t,1),flush=True)
    out=pd.concat(records,ignore_index=True)
    summary=out.groupby(['key','kernel','length','days'],as_index=False).agg(tracks=('track','size'),mae=('mae','mean'),
        raw=('raw','mean'),control=('control','mean'),rmse=('rmse','mean'),corr=('corr','mean')).sort_values('mae')
    out.to_csv(ROOT/f'loo_{fold}.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    summary.to_csv(ROOT/f'loo_{fold}_params.csv',index=False,float_format='%.9f')
    first=summary.iloc[0]
    opt=(first.kernel,int(first.length),int(first.days))
    if fold=='all':
        q=q.assign(pred=np.load(folder/(key(*opt)+'.npy')))
        q.to_csv(ROOT/'altimeter_holdout.csv.gz',index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    else:
        rows=[]
        for label,m in [('tuned',opt),('fixed',('SE',65,9))]:
            p=direct(d,target,m)
            rows.append(scores(target,p,m,label))
        pd.concat(rows,ignore_index=True).to_csv(ROOT/f'satellite_{fold}.csv',index=False,float_format='%.9f')
def main():
    q=observations()
    test=q.groupby('track').head(8).iloc[:96].reset_index(drop=True)
    for k in ['SE','M32']:loo(test,(k,65,9),test=True)
    if len(sys.argv)>1 and sys.argv[1]=='test':
        print(q.shape,q.sat.value_counts(),q.valid.sum())
        return
    for fold in (sys.argv[1:] or ['all','j2','sa','c2']):experiment(q,fold)
if __name__=='__main__':main()
