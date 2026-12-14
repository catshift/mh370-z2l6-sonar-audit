"""Unconstrained repeated-window consistency on historical controls. Windows overlap."""
from linefit import *
def recover(d):
    x=d.est.to_numpy();a=d.center.to_numpy()
    u=d.peak.to_numpy()>.35
    roll=cycle(x[:,None]-x[None,:])<=175
    support=(roll&u[:,None]).sum(0)
    i=support.argmax()
    hits=roll[:,i]&u
    if hits.sum()<4:return dict(n=0,strong=u.sum(),phase=np.nan,stability=0,control=False)
    # Lift nearby estimates to the same 1700 m cycle.
    aligned=x+1700*np.rint((x[i]-x)/1700)
    b=theilslopes(aligned[hits],a[hits])
    phase=(b.intercept+850)%1700-850
    return dict(n=hits.sum(),strong=u.sum(),phase=phase,stability=hits.mean(),control=hits.mean()>=.65,
        steepness=b.slope,axis=53+np.degrees(np.arctan(b.slope)),mad=np.median(abs(aligned[hits]-b.slope*a[hits]-b.intercept)))
def run():
    rows=[];windows=[]
    with rio.open(data.tif('Tow')) as f:
        for j,r in targets57().iterrows():
            w=raw(f,r,12,5400)
            values=next(values58(w))[1]
            b=[]
            for t in range(-3000,3600,100):
                est,score=predict58(w,values,53.,along=350,center=t)
                b.append(dict(center=t,**est))
            a=pd.DataFrame(b)
            windows.append(a.assign(ix=j))
            for label,mask in [('all',np.ones(len(a),bool)),('outside',(a.center<=-700)|(a.center>=1400))]:
                u=recover(a[mask]);p=u['phase']
                rows.append(dict(ix=j,name=r.ref,record=r.record,subset=label,err=min(cycle(p-r.record),cycle(p+r.record)),**u))
    d=pd.DataFrame(rows)
    d.to_csv(P58/'stability.csv',index=False,float_format='%.8f')
    pd.concat(windows,ignore_index=True).to_csv(P58/'windows.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    v=d[d.control&(d.ix!=0)]
    print(v[['ix','subset','record','phase','err','axis','n','strong','mad']].round(2).to_string(index=False),flush=True)
    rng=np.random.default_rng(4372)
    samples=[]
    for key,y in d[(d.ix>0)&d.record.notna()].groupby('subset'):
        for threshold in [0.,.40,.65,.80]:
            a=y[(y.stability>=threshold)&(y.n>0)];r=a.record.to_numpy();p=a.phase.to_numpy()
            if not len(r):continue
            s=r[rng.random((9999,len(r))).argsort(1)]
            err=np.minimum(cycle(p-s),cycle(p+s))
            samples.append(dict(subset=key,fraction=threshold,n=len(r),n100=(a.err<=100).sum(),p50=a.err.median(),max=a.err.max(),
                          perm=np.median(err),p=(np.sum(np.median(err,1)<=a.err.median())+1)/10000))
    t=pd.DataFrame(samples);t.to_csv(P58/'repeat.csv',index=False,float_format='%.8f');print(t.round(3).to_string(index=False))
if __name__=='__main__':run()
