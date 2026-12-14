"""Score full-arc drift particles at the end of their approach, with alternative age models."""
from trackback import HOME,d,pd,np,SST
from chronology import profiles,age,eq2
from rerank import get_t
from scipy.ndimage import map_coordinates
from scipy.stats import spearmanr
def criteria():
    ref,days,obs=get_t()
    yield 'archive155',np.arange(154,-1,-1),ref
    yield 'archive49',154-days,obs
    for tag,w,delta in profiles():
        if tag=='G2':continue
        for kind in (['S9','linear45','empirical','linear154','fast'] if tag=='G1' else ['S9','empirical']):
            ages=age(w,kind)
            yield tag+'_'+kind,ages[-1]-ages,eq2(delta)
def rate_along(t,X,Y,lat,idx,case,anchor,sea,pid):
    # Index into each particle's own UTC sample grid. Interpolate only to earlier times.
    q=pd.DataFrame(dict(case=case,id=pid,south=lat,anchor=anchor,day=t[idx],km=d.hav(X[np.arange(len(X)),idx],Y[np.arange(len(X)),idx],55.5,-21.1)))
    for key,prior,ref in criteria():
        pr=idx[:,None]-prior[None,:]*2
        assert pr.min()>=0
        j=np.arange(len(X))[:,None]
        a=np.floor(pr).astype(int)
        b=np.ceil(pr).astype(int)
        v=pr-a
        lon=X[j,a]*(1-v)+X[j,b]*v
        lat_at=Y[j,a]*(1-v)+Y[j,b]*v
        s=sea(t[idx][:,None]-prior[None,:],lat_at,lon)
        assert np.isfinite(s).all()
        error=s-ref[None,:]
        q[key]=np.sqrt(np.mean(error**2,axis=1))
        q[key+'_shape']=np.std(error,axis=1)
        q[key+'_bias']=np.mean(error,axis=1)
        q[key+'_swing']=s[:,-1]-s[:,0]
    return q
def run():
    sea=SST()
    output=[]
    for case in ['fast','proxy']:
        a=np.load(HOME/f'replay_{case}.npz')
        X,Y=a['xy'].transpose(2,0,1).astype(float)
        t=a['t']
        ds=d.hav(X[:,-41:],Y[:,-41:],55.5,-21.1)
        m=np.where(np.isfinite(ds),ds,np.inf)
        for rule,j in [('end',np.full(len(X),len(t)-1)),('approach',np.argmin(m,axis=1)+len(t)-41)]:
            keep=m[np.arange(len(X)),j-(len(t)-41)]<=600
            q=rate_along(t,X[keep],Y[keep],a['lat'][keep],j[keep],case,rule,sea,a['id'][keep])
            output.append(q)
    scores=pd.concat(output,ignore_index=True)
    scores.to_csv(HOME/'shell_particles.csv.gz',index=False,float_format='%.5f')
    return scores
def summarize(scores):
    results=[]
    co=[]
    models=[k for k,_,_ in criteria()]
    for (case,rule),a in scores.groupby(['case','anchor']):
        for threshold in [50,150,220,300,600]:
            b=a[a.km<=threshold]
            if len(b)<1:continue
            for label,c in [('all',b),('26–32',b[b.south<=32]),('34.25–36',b[b.south.between(34,36)]),('37.5–39.5',b[b.south>36])]:
                if len(c)==0:continue
                for mod in models:
                    error=c[mod]
                    q=dict(case=case,anchor=rule,km=threshold,lat=label,model=mod,n=len(c),
                           n_lt1=(error<1).sum(),median=error.median(),min=error.min(),q10=error.quantile(.1),
                           shape=c[mod+'_shape'].median(),bias=c[mod+'_bias'].median(),swing=c[mod+'_swing'].median(),
                           best_lat=c.loc[error.idxmin(),'south'],best_id=c.loc[error.idxmin(),'id'])
                    results.append(q)
            for u,v in [('archive155','archive49'),('archive155','G1_S9'),('G1_S9','G3_S9'),
                        ('G1_S9','G4_S9'),('G1_empirical','G3_empirical'),('G1_empirical','G4_empirical')]:
                if len(b)<10:continue
                N=int(np.ceil(len(b)*.1))
                x=b.nsmallest(N,u);y=b.nsmallest(N,v)
                co.append(dict(case=case,anchor=rule,km=threshold,u=u,v=v,n=len(b),
                             rho=spearmanr(b[u],b[v]).statistic,top10pct_n=N,common=len(set(x.id)&set(y.id)),
                             v_median=b[v].median(),v_within_top_u=x[v].median()))
    pd.DataFrame(results).to_csv(HOME/'shell_summary.csv',index=False,float_format='%.5f')
    pd.DataFrame(co).to_csv(HOME/'shell_correlations.csv',index=False,float_format='%.5f')
if __name__=='__main__':summarize(run())
