"""Nearest previous examples, compared with random sets of peak locations conditional on acquisition."""
from geodata import *
from pyproj import Geod
from scipy.stats import hypergeom
GEOD=Geod(ellps='WGS84')
TARGETS=[
('F0','flight',35.,93.04),('F1','flight',38.25,87.99),
('F2','flight',37.5,89.27),('F3','flight',37.75,88.86),
('G1887','image',35.528,92.764),('G2333','image',34.910,91.),('G2009','image',35.359,91.660),
('G2143','image',35.177,91.878),('G2136','image',35.180,91.110),
('R','terrain',34.52,93.84)]
SEED=837019
def deltas(q,targets=TARGETS):
    x=q.x.to_numpy();y=q.y.to_numpy()
    out=[]
    for label,k,lat,lon in targets:
        a,b,d=GEOD.inv(x,y,np.full_like(x,lon),np.full_like(y,-lat))
        out.append(d*.001)
    return np.column_stack(out)
def draw(rng,pool,k,n):
    # Uniform, without replacement within each set. Keep the point index, not its rank.
    m=len(pool)
    assert 0<k<=m
    if m<2*k:
        r=np.argpartition(rng.random((n,m)),k-1,axis=1)[:,:k]
        return pool[r]
    pick=np.empty((n,k),dtype=np.int32)
    for j in range(k):
        a=rng.integers(0,m,n)
        while j:
            dup=(a[:,None]==pick[:,:j]).any(axis=1)
            if not dup.any():break
            a[dup]=rng.integers(0,m,dup.sum())
        pick[:,j]=a
    return pool[pick]
def get():
    r=pd.read_csv(HOME/'isolation.csv.gz',low_memory=False)
    s=pd.read_csv(HOME/'isolation_terrain.csv.gz').query('kind=="peak"')
    p=r.merge(s[['number','slope_p90']],on='number',how='left',validate='1:1')
    assert len(r)==len(p)==50456 and p.slope_p90.isna().sum()==0
    v=pd.read_csv(HOME/'dense_ranks.csv.gz')
    q=v.query('case=="actual" and min_score>=1.5').sort_values('rank').copy()
    assert len(q)==26 and q.pass_both.min()==5
    return p,q
def run():
    p,q=get()
    p['band']=np.floor(-p.y).astype(int)*10+(p.slope_p90>15.).astype(int)
    nearest=deltas(q);best=nearest.min(axis=0)
    labels=[k for k,*_ in TARGETS]
    table=[]
    for j,(tag,type_,south,lon) in enumerate(TARGETS):
        near=q.iloc[nearest[:,j].argmin()]
        table.append(dict(target=tag,group=type_,south=south,lon=lon,nearest=int(near.number),rank=int(near['rank']),
                          km=best[j],n5=(nearest[:,j]<=5).sum(),n10=(nearest[:,j]<=10).sum(),n25=(nearest[:,j]<=25).sum()))
    t=pd.DataFrame(table)
    t.to_csv(HOME/'reference_nearest.csv',float_format='%.6f',index=False)
    print(t.round(3).to_string(index=False))
    rng=np.random.default_rng(SEED);N=100000
    stats=[];groups=[]
    for cut in [0,1]:
        h=p[p.isolation>=cut].reset_index(drop=True)
        assert len(h)==[50456,1039][cut]
        distances=deltas(h)
        mem=h.number.isin(q.number)
        assert mem.sum()==len(q)
        for strat in ['simple','bands']:
            sets=[]
            for tag,g in h.groupby('band' if strat=='bands' else np.zeros(len(h))):
                k=mem.loc[g.index].sum()
                if k:
                    groups.append(dict(total=len(h),method=strat,bin=tag,population=len(g),drawn=k))
                    sets.append(draw(rng,g.index.to_numpy(),k,N))
            ix=np.column_stack(sets)
            assert ix.shape==(N,len(q)) and (np.diff(np.sort(ix,axis=1),axis=1)>0).all()
            minima=np.column_stack([distances[ix,j].min(axis=1) for j in range(len(labels))])
            for target,idx in ([(tag,[j]) for j,tag in enumerate(labels)]+
                               [('flight',list(range(4))),('image',list(range(4,9))),('all',list(range(10)))]):
                z=minima[:,idx].min(axis=1)
                km=best[idx].min()
                stats.append(dict(total=len(h),method=strat,target=target,observed_km=km,n=N,closer=(z<=km+1.e-6).sum(),
                        share=(z<=km+1.e-6).mean(),median_km=np.median(z),n5=(z<=5).sum(),n10=(z<=10).sum(),n25=(z<=25).sum()))
    g=pd.DataFrame(groups)
    g.to_csv(HOME/'reference_bins.csv',index=False)
    res=pd.DataFrame(stats)
    res.to_csv(HOME/'reference_draws.csv',index=False,float_format='%.7f')
    print(res.query('target in ["F3","all","flight","image"]')[['total','method','target','observed_km','share','median_km','n5']].round(4).to_string(index=False))
    print(g.groupby(['total','method']).population.min())
def concentration():
    """Post-hoc cluster diagnostic. Exact tails conditional on an arbitrary null of exchangeable peaks."""
    p,q=get()
    p['band']=np.floor(-p.y).astype(int)*10+(p.slope_p90>15.).astype(int)
    rows=[]
    for omit_known in [False,True]:
        for cut in (0,1):
            h=p[(p.isolation>=cut)&((p.GA_m>250)|np.logical_not(omit_known))].reset_index(drop=True)
            selected=h.number.isin(q.number)
            d=deltas(h)
            for strata in [False,True]:
                groups=list(h.groupby('band' if strata else np.zeros(len(h))))
                for j,(tag,*_) in enumerate(TARGETS):
                    for r in (5,10,25):
                        nearby=d[:,j]<=r
                        observed=(nearby&selected).sum()
                        prob=np.array([1.])
                        for _,g in groups:
                            n=selected.loc[g.index].sum()
                            if n:prob=np.convolve(prob,hypergeom.pmf(np.arange(n+1),len(g),nearby[g.index].sum(),n))
                        assert np.isclose(prob.sum(),1.)
                        rows.append(dict(omit_GA=int(omit_known),cut=cut,strata=int(strata),population=len(h),draw=selected.sum(),
                              target=tag,radius=r,candidates=nearby.sum(),observed=observed,mean=np.arange(len(prob))@prob,
                              tail=prob[observed:].sum(),adjusted_30=min(1.,prob[observed:].sum()*30)))
    v=pd.DataFrame(rows)
    v.to_csv(HOME/'reference_counts.csv',index=False,float_format='%.8f')
    print(v.query('target=="F3" and strata==1 and cut==1')[['omit_GA','draw','radius','observed','mean','tail']].round(4).to_string(index=False))
if __name__=='__main__':run();concentration()
