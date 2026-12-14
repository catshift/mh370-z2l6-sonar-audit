"""Exploratory reverse check on archive labels. Test partition for refitting only, not a new experiment."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
from rerank import dtw,scores,sample,np,pd,get_t,HOME,CACHE
sys.path.insert(0,str(HOME.parent))
from native import ptr,library
from scipy.optimize import least_squares
from scipy.stats import spearmanr
lib=library(HOME/'cost.cpp')
lib.distance_grad.restype=None
def evaluate(a,ref,r=3,jac=False):
    n,m=a.shape[1],len(ref)
    assert max(n,m)<=256 and 0<=r<=30 and a.dtype==ref.dtype==np.float64
    s=np.empty(len(a))
    g=np.empty((len(a),m)) if jac else None
    lib.distance_grad(len(a),n,m,r,ptr(a),ptr(ref),ptr(s),ptr(g) if jac else None)
    return (s,g) if jac else s
def check():
    rng=np.random.default_rng(333)
    x=rng.normal(size=(6,64))
    y=rng.normal(size=64)
    for r in [0,1,3,10]:
        v,j=evaluate(x,y,r,True)
        assert np.allclose(dtw(x,y,r),v)
        direct=rng.normal(size=64)
        assert np.allclose((evaluate(x,y+direct*1e-6,r)-evaluate(x,y-direct*1e-6,r))/2e-6,j@direct,atol=1e-6)
    print('distances and derivatives verified',flush=True)
def compare(tag,table):
    u=sample(tag)[2][:,::2]
    score=scores(table)
    finite=np.isfinite(score)
    tr=np.random.default_rng(326).permutation(len(u))
    stop=min(90,u.shape[1])
    missing=~np.isfinite(u)
    mismatches=(np.maximum.accumulate(missing,axis=1)!=~finite[:,None]).sum(axis=0)
    dataset=[]
    ref=get_t()[0]
    candidates=[]
    for n in range(25,stop+1):
        ok=finite&~missing[:,:n].any(axis=1)
        ix=tr[ok[tr]][:2000]
        a=np.array(u[ix,:n],order='C',dtype='d')
        v=score[ix]
        for interp,baseline in [('first',ref[:n]),('rescale',np.interp(np.linspace(0,154,n),np.arange(155),ref))]:
            d=evaluate(a,baseline)
            err=np.mean((d-v)**2)**.5
            r=np.corrcoef(d,v)[0,1]
            dataset.append(dict(paths=tag,score=table,n=n,mismatches=mismatches[n-1],mapping=interp,raw_err=err,r=r))
            candidates.append((r,n,interp))
    if (tag=='Jan17' and table=='Apr5') or (tag=='Apr5' and table=='Jan17'):
        print(tag,table,'best r, n,map',max(candidates),flush=True)
        tests=[(64,3),(max(candidates)[1],3),(64,1),(64,6),(64,0)]
        if tag=='Apr5':tests += [(n,3) for n in (37,38,39,40,42,43)]
    else:tests=[]
    stats=[];lines=[]
    for n,r in sorted(set(tests)):
        ok=finite&~missing[:,:n].any(axis=1)
        # Do not reuse any starts among calibration and test, even when repeated with new dispersal.
        period={'Jan17':6534,'Apr5':5650}[tag]
        splits=np.random.default_rng(24712).permutation(period)
        train=np.isin(np.arange(len(u))%period,splits[:1200])
        i=tr[ok[tr]&train[tr]][:4200]
        k=tr[ok[tr]&~train[tr]]
        a=np.array(u[i,:n],order='C',dtype='d')
        v=score[i]
        last=None
        def fn(t,jac=False):
            nonlocal last
            if last is None or not np.array_equal(t,last[0]):
                y,j=evaluate(a,np.ascontiguousarray(t),r,True)
                last=(t.copy(),y-v,j)
            return last[1+int(jac)]
        fit=least_squares(fn,ref[:n],jac=lambda t:fn(t,True),bounds=(16.,33.),max_nfev=50,ftol=1e-9)
        b=np.array(u[k,:n],order='C',dtype='d')
        t=score[k]
        for method,s in [('prefix',ref[:n]),('recovered',fit.x)]:
            d=evaluate(b,s,r)
            rm=np.mean((d-t)**2)**.5
            ids=np.argsort(d)[:50]
            true=np.argsort(t)[:50]
            stats.append(dict(paths=tag,score=table,n=n,radius=r,method=method,train=len(a),holdout=len(b),
                              rmse=rm,p99=np.quantile(abs(d-t),.99),median_abs=np.median(abs(d-t)),spearman=spearmanr(d,t).statistic,
                              pearson=np.corrcoef(d,t)[0,1],top50_common=len(set(ids)&set(true)),mismatches=mismatches[n-1]))
        print(tag,n,r,'rmse, rho, common50',round(rm,7),round(stats[-1]['spearman'],6),stats[-1]['top50_common'],flush=True)
        for j,t in enumerate(fit.x):lines.append(dict(paths=tag,score=table,n=n,radius=r,i=j,fit=t,prefix=ref[j]))
    return dataset,stats,lines
def run():
    check()
    reports=[[],[],[]]
    for k,v in [('Jan17','Apr5'),('Apr5','Jan17'),('Feb25','Feb25'),('Apr5','Apr5'),('Jan17','Jan17')]:
        for a,b in zip(reports,compare(k,v)):a+=b
    for table,file in zip(reports,('prefix_sweep','prefix_fit','prefix_ref')):
        pd.DataFrame(table).to_csv(HOME/(file+'.csv'),index=False,float_format='%.9f')
if __name__=='__main__':run()
