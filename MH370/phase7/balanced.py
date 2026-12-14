"""Forward drift on altimeter-only reconstructions, with fixed seed and field ablations."""
from geostrophy import TRIALS,GP,data
from aggregate import *
from exchange import mesh
from stress import SITES
from scipy.interpolate import RegularGridInterpolator
def load(k,jobs=5):
    t,y,x,z=data('all','NRT') if k=='alternate' else data(k)
    e=mesh(t,y,x,z,engine('march',jobs=jobs))
    rng=np.random.default_rng(72)
    p=rng.uniform([.02,-39,87],[15.1,-32,98],(2200,3))
    observed=RegularGridInterpolator((t,y,x),z)(p)
    simulated=e.velocity(params(p[:,2],p[:,1],p[:,0],'current'))
    assert np.max(abs(simulated-observed))<.00016
    return e
def output_for(k,e,r,n=100000,seed=73391):
    tag=GP/f'particles-{k}-{r.site}-{n}-{seed}.csv'
    if tag.is_file():return pd.read_csv(tag)
    rows=[]
    for m in list(FLOWS)[:4]:
        x,y=np.full(n,r.lon),np.full(n,r.lat)
        p=params(x,y,T0,FLOWS[m],K=250,capture=-1,key=np.arange(n)+int(r.id)*n)
        steps=round((T1-T0)/.25)
        z,_=e.positions(p,T1-T0,h=(T1-T0)/steps,seed=seed)
        exited=z[:,3]!=0
        z[exited,:2]=np.nan
        arrive=arrivals(z[:,:2],n,True).iloc[0].to_dict()
        v=dict(field=k,site=r.site,id=r.id,model=m,n=n,exit=int(exited.sum()),K=250,seed=seed,
               lon=r.lon,lat=r.lat,mean_x=np.nanmean(z[:,0]),mean_y=np.nanmean(z[:,1]),**arrive)
        rows.append(v)
    out=pd.DataFrame(rows)
    out.to_csv(tag.with_suffix('.tmp'),index=False,float_format='%.10g')
    tag.with_suffix('.tmp').replace(tag)
    return out
def main():
    pts=pd.read_csv(ROOT/'targets.csv')
    t=time.perf_counter();rows=[]
    for k in [*TRIALS,'alternate']:
        e=load(k)
        selection=pts if k=='all' else pts[pts.site.isin(SITES)]
        for r in selection.itertuples():
            rows.append(output_for(k,e,r))
        print('balanced',k,len(rows),round(time.perf_counter()-t,1),flush=True)
        del e
    a=pd.concat(rows,ignore_index=True)
    a.to_csv(ROOT/'balanced.csv.gz',index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    d=a[a.model.isin(MAIN)]
    q=d.groupby(['field','site'],as_index=False)[['n','exit','f1','f2','f3','f4','f4_r5_5']].sum()
    z=q[['f1','f3','f4']].to_numpy()/q.n.to_numpy()[:,None]
    q['geomean']=np.prod(z,axis=1)**(1/3)
    q['weakest']=z.min(1)
    q.to_csv(ROOT/'balanced_summary.csv',index=False,float_format='%.10g')
    print(q[q.site=='east1'].to_string(index=False),flush=True)
if __name__=='__main__':main()
