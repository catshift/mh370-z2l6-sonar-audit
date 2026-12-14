"""Check whether small subsets of the archived series are sufficient to reproduce the scores."""
from prefix import *
def make_refs(n):
    ref,days,obs=get_t()
    return {'input':obs,'minus0':obs[1:],'minusLast':obs[:-1],'first49':ref[:49],
            'first51':ref[:51],'first52':ref[:52],'first50':ref[:50],
            'every3':ref[::3].copy(),'first':ref[:n],'first48':ref[:48],
            'input+last':np.r_[obs,obs[-1]],'input+one':np.insert(obs,1,(obs[0]+obs[1])/2)}
def screen(tag,table,nr):
    x=sample(tag)[2][:,::2]
    s=scores(table)
    ids=np.r_[np.argsort(s)[:12],np.random.default_rng(121).integers(50000,size=80)]
    results=[]
    for n in nr:
        valid=np.isfinite(s[ids])&np.isfinite(x[ids,:n]).all(axis=1)
        a=np.array(x[ids[valid],:n],dtype='d',order='C')
        v=s[ids[valid]]
        for key,b in make_refs(n).items():
            for r in [0,1,2,3,4,5,6,8,10,20]:
                d=evaluate(a,np.ascontiguousarray(b),r)
                err=np.mean((v-d)**2)**.5
                results.append([err,tag,table,n,r,key,np.corrcoef(v,d)[0,1]])
    print('screen',sorted(results)[:3],flush=True)
    return results
def fit(tag,table,n,r,k0):
    x=sample(tag)[2][:,::2]
    s=scores(table)
    ok=np.isfinite(x[:,:n]).all(axis=1)&np.isfinite(s)
    period={'Jan17':6534,'Apr5':5650}[tag]
    splits=np.random.default_rng(24712).permutation(period)
    train=np.isin(np.arange(len(x))%period,splits[:1200])
    i=np.random.default_rng(326).permutation(np.flatnonzero(ok&train))[:3700]
    k=np.flatnonzero(ok&~train)
    a=np.array(x[i,:n],order='C',dtype='d')
    v=s[i]
    last=None
    def fn(t,jac=False):
        nonlocal last
        if last is None or not np.array_equal(t,last[0]):
            y,j=evaluate(a,np.ascontiguousarray(t),r,True)
            last=(t.copy(),y-v,j)
        return last[1+int(jac)]
    start=make_refs(n)[k0]
    res=least_squares(fn,start,jac=lambda t:fn(t,True),bounds=(16.,33.),max_nfev=30,ftol=1e-9)
    b=np.array(x[k,:n],order='C',dtype='d')
    t=s[k]
    stats=[]
    for method,ref in [('raw',start),('fit',res.x)]:
        d=evaluate(b,np.ascontiguousarray(ref),r)
        stats.append(dict(paths=tag,score=table,n=n,radius=r,reference=k0,method=method,
            rmse=np.mean((d-t)**2)**.5,mae=np.median(abs(d-t)),r=np.corrcoef(d,t)[0,1],
            top50=len(set(np.argsort(d)[:50])&set(np.argsort(t)[:50])),n_test=len(t)))
    print(tag,n,r,k0,'rmse',*[round(z['rmse'],6) for z in stats],'common',stats[-1]['top50'],flush=True)
    line=[dict(paths=tag,n=n,radius=r,reference=k0,i=j,T=t0,T_fit=t1) for j,(t0,t1) in enumerate(zip(start,res.x))]
    return stats,line
if __name__=='__main__':
    check()
    allres=[];final=[];temps=[]
    for tag,table,ns in [('Apr5','Jan17',range(33,47)),('Jan17','Apr5',range(61,67))]:
        a=screen(tag,table,ns)
        allres+=a
        tests={(s[3],s[4],s[5]) for s in sorted(a)[:2]}|{(38 if tag=='Apr5' else 64,3,'input')}
        for z in sorted(tests):
            st,ln=fit(tag,table,*z)
            final+=st;temps+=ln
    pd.DataFrame(allres,columns=['rmse','paths','score','n','radius','ref','r']).sort_values('rmse').to_csv(HOME/'inverse_scan.csv.gz',index=False)
    pd.DataFrame(final).to_csv(HOME/'inverse_eval.csv',index=False)
    pd.DataFrame(temps).to_csv(HOME/'inverse_ref.csv',index=False)
