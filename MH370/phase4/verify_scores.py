"""Independent NumPy verification of the score files in Herbert v4, no compiled kernel needed.
The strings Jan17, Apr5 and Feb25 are *file labels*. No assumption is made about provenance.
"""
from rerank import sample,get_t,scores,HOME,pd,np,AGES,dist
from scipy.stats import spearmanr
from dtw import slow
from figurecheck import extract
from scipy.ndimage import maximum_filter1d,minimum_filter1d
def distance(x,y,r=3):
    # State (i,j) consumes indices through i and j. The rectangular band accounts for difference in lengths.
    n,b=x.shape
    a=len(y)
    if n==0:return np.empty(0)
    # Transpose and promote before subtraction to retain the exact float32 inputs as doubles.
    x=np.ascontiguousarray(x.T,dtype='d')
    base=np.full(n,np.inf)
    prev={-1:np.zeros(n)}
    for i,ref in enumerate(y):
        row={}
        for j in range(max(0,i-r-max(a-b,0)),min(b,1+i+r+max(b-a,0))):
            z=np.minimum(prev.get(j-1,base),prev.get(j,base))
            z=np.minimum(z,row.get(j-1,base))
            row[j]=z+(x[j]-ref)**2
        prev=row
    return np.sqrt(prev[b-1])
def score_part(x,ref):
    valid=np.isfinite(x)
    n=valid.sum(axis=1)
    stop=np.arange(x.shape[1])[None,:]<n[:,None]
    clean=np.all(valid==stop,axis=1)&(n!=0)
    result=np.full(len(x),np.inf)
    for m in np.unique(n[clean]):
        ids=np.flatnonzero(clean&(n==m))
        for i in range(0,len(ids),7000):
            idx=ids[i:i+7000]
            result[idx]=distance(x[idx,:m],ref)
    return result
def test():
    rng=np.random.default_rng(9)
    for n in [2,7,52]:
        x=rng.normal(size=(6,n));y=rng.normal(size=n)
        assert np.allclose(distance(x,y),[slow(u,y,3) for u in x])
        assert np.allclose(distance(x,y[:n//2]),[distance(y[None,:n//2],u)[0] for u in x])
        assert np.allclose(distance(x,y,n),[slow(u,y,n) for u in x])
    assert distance(np.array([[1,2,2,2,3]]),np.array([1,2,3]),0)[0]==0.
def run():
    test();ref=get_t()[0]
    report=[];sensitivity=[];impact=[]
    for tag,table in [('Apr5','Jan17'),('Jan17','Apr5'),('Feb25','Feb25')]:
        X,Y,T=sample(tag)
        original=scores(table)
        short=1+AGES[tag]//3
        y=ref[:52]
        x=T[:,::2]
        d=score_part(x[:,:short],y)
        mask=np.isfinite(d)&np.isfinite(original)
        both=np.isinf(d)&np.isinf(original)
        error=abs(d[mask]-original[mask])
        passcount=(error<=5.1e-9).sum()
        top=lambda v,k:np.argsort(v,kind='stable')[:k]
        o=top(original,50);q=top(d,50)
        # Exact unordered matches, even after hypothetical arbitrary reassignment of IDs.
        v=np.sort(original[np.isfinite(original)])
        u=d[np.isfinite(d)]
        k=np.searchsorted(v,u)
        gap=np.minimum(abs(u-v[np.maximum(0,k-1)]),abs(u-v[np.minimum(k,len(v)-1)]))
        rec=dict(paths=tag,scores=table,n_path=short,n_ref=52,n_valid=mask.sum(),n_hit=passcount,n_both_inf=both.sum(),
                    n_inf_disagree=(~(mask|both)).sum(),max_error=error.max(),med_error=np.median(error),common50=len(set(o)&set(q)),
                    unordered_close=(gap<=5.1e-9).sum(),rho=spearmanr(d[mask],original[mask]).statistic)
        report.append(rec);print(rec,flush=True)
        if tag!='Feb25':
            assert passcount+both.sum()==50000 and error.max()<5.01e-9 and np.array_equal(o,q)
        if tag=='Jan17':
            assert np.flatnonzero(mask&~np.isfinite(x[:,short-1])).tolist()==[32563]
        for variable,config in [('path_minus1',x[:,:short-1]),('path_plus1',x[:,:short+1]),('shift_day',x[:,1:short+1]),('stride3days',x[:,::3])]:
            a=score_part(config,y)
            ok=np.isfinite(a)&np.isfinite(original)
            errs=abs(a[ok]-original[ok])
            sensitivity.append(dict(paths=tag,score=table,alternative=variable,n=ok.sum(),pass_count=(errs<=5.1e-9).sum(),
                            median_err=np.median(errs),rho=spearmanr(a[ok],original[ok]).statistic))
        # When comparing with a full trajectory, stretch the entire 155 values explicitly; see REPORT.
        full=score_part(x,np.interp(np.linspace(0,154,x.shape[1]),np.arange(155),ref))
        full[~np.isfinite(x).all(axis=1)]=np.inf
        valid=np.isfinite(d+full)
        order=np.argsort(full).argsort()+1
        for kind,v0 in [('file',original),('first_third',d),('complete',full)]:
            rows=top(v0,5)
            for rank,i in enumerate(rows,1):
                impact.append(dict(paths=tag,scorefile=table,ranking=kind,rank=rank,id=i+1,score=v0[i],full_rank=order[i] if np.isfinite(full[i]) else np.nan,
                        first_part_score=d[i],complete_score=full[i],end_km=dist(X[i,-1],Y[i,-1]),lon0=X[i,0],lat0=Y[i,0]))
        report[-1].update(n_full_valid=valid.sum(),rho_first_complete=spearmanr(d[valid],full[valid]).statistic,
                    common50_full=len(set(top(d,50))&set(top(full,50))))
    pd.DataFrame(report).to_csv(HOME/'score_proof.csv',index=False)
    pd.DataFrame(sensitivity).to_csv(HOME/'score_controls.csv',index=False)
    pd.DataFrame(impact).to_csv(HOME/'score_impact.csv',index=False,float_format='%.8f')
    bounds=[]
    for idx,s in extract():
        for n in [52,155]:
            for rad,tol in [(3,0.),(4,.1)]:
                y=ref[:n];x=s[:n]
                hi=maximum_filter1d(y,2*rad+1,mode='nearest')+tol
                lo=minimum_filter1d(y,2*rad+1,mode='nearest')-tol
                gap=np.maximum(0,np.maximum(lo-x,x-hi))
                bounds.append(dict(id=idx,n=n,days=np.isfinite(x).sum(),radius=rad,tol=tol,file=scores('Feb25')[idx-1],
                            envelope=np.sqrt(np.nansum(gap**2)),linear_fill=distance(np.interp(np.arange(n),np.where(np.isfinite(x))[0],x[np.isfinite(x)])[None,:],y)[0]))
    pd.DataFrame(bounds).to_csv(HOME/'figure_length.csv',index=False,float_format='%.7f')
if __name__=='__main__':run()
