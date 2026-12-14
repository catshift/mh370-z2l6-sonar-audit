"""Do the visual ratings yield spatially separate clues? Conditional randomization within each frame."""
from registration import *
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import connected_components
import math,itertools
RADIUS=[.25,1.,5.]
def locations(q):return np.column_stack(xy(q.lon,q.lat))
def labels(q,km):
    a=locations(q)
    d=cdist(a,a)
    n,k=connected_components(d<=km,directed=False)
    return n,k
def collapse(q,km=1.):
    groups=[]
    for f,z in q.groupby('scene'):
        n,k=labels(z,km)
        for i in range(n):
            a=z[k==i]
            coords=locations(a)
            groups.append(dict(scene=f,cluster=i+1,size=len(a),members=' '.join(map(str,a.object.tolist())),
                                x=a.lon.mean(),y=a.lat.mean(),span=cdist(coords,coords).max()))
    return pd.DataFrame(groups)
def stats(d):
    n,m,_=d.shape
    i,j=np.triu_indices(m,k=1)
    nearest=d.min(axis=1)
    return np.column_stack([-nearest.mean(axis=1),-np.median(nearest,axis=1),
                            *[(d[:,i,j]<=r).sum(axis=1) for r in RADIUS]])
def permutation(q,level,rep=100000,seed=111038):
    indices=np.flatnonzero(q.rating>=level);n=len(indices)
    if n<2 or n==len(q):return []
    coords=locations(q);dist=cdist(coords,coords)
    np.fill_diagonal(dist,np.inf)
    obs=stats(dist[np.ix_(indices,indices)][None,:,:])[0]
    total=math.comb(len(q),len(indices))
    rng=np.random.default_rng(seed)
    if total<=rep:
        samples=np.array(list(itertools.combinations(range(len(q)),n)))
    else:
        keys=rng.random((rep,len(q)))
        samples=np.sort(np.argpartition(keys,n,axis=1)[:,:n],axis=1)
    result=np.concatenate([stats(dist[k[:,:,None],k[:,None,:]]) for k in np.array_split(samples,1+len(samples)//1500)])
    count=(result>=obs[None,:]-1.e-8).sum(axis=0)
    pad=int(total>rep)
    rows=[]
    for j,stat in enumerate(['mean_nearest_km','median_nearest_km','pairs_250m','pairs_1km','pairs_5km']):
        sign=-1 if j<2 else 1
        rows.append(dict(scene=int(q.scene.iloc[0]),level=level,n=n,all=len(q),stat=stat,observed=sign*obs[j],
                  null_mean=sign*result[:,j].mean(),count=count[j],draws=len(result),exact=not pad,
                  fraction=(count[j]+pad)/(len(result)+pad)))
    return rows
def main():
    t=objects();groups=[];rows=[]
    for threshold in (5,4):
        for r in RADIUS:
            a=collapse(t[t.rating>=threshold],r)
            a['level']=threshold;a['km']=r;groups.append(a)
        for scene,q in t.groupby('scene'):
            rows.extend(permutation(q,threshold,seed=111038+10*threshold+scene))
    a=pd.concat(groups,ignore_index=True)
    a.to_csv(ROOT/'clusters.csv',index=False,float_format='%.7f')
    b=pd.DataFrame(rows)
    b.to_csv(ROOT/'permutation.csv',index=False,float_format='%.8f')
    print(a.groupby(['level','km','scene']).size().unstack(fill_value=0))
    print(a.query('level==5 and km==1').to_string(index=False))
    print(b.query('level==5 and scene==4').round(5).to_string(index=False))
if __name__=='__main__':main()
