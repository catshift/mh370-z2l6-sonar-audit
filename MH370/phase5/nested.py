"""Controlled day-447 regional replay of the available Réunion-bound ensemble.
Resolution changes use the same midpoint scheme, diffusion stream, coast and common domain.
"""
from reunion import *
import copy
SPLIT=447
SHARED=('coarse','current','wave','fine')
def subset(a,b,water,wave):
    e=copy.copy(a)
    if water:e.water,e.w=b.water,b.w
    if wave:e.wave,e.a=b.wave,b.a
    e.start,e.end,e.extent=b.start,b.end,b.extent
    e.cfg=a.cfg.copy()
    e.cfg[:22]=np.r_[e.w,e.a,e.extent]
    return e
def scenarios(jobs):
    a=Engine('first',jobs=jobs)
    b=Engine('run',jobs=jobs)
    return dict(global_replay=a,**{k:subset(a,b,i%2,i//2) for i,k in enumerate(SHARED)})
def test(z):
    x,y,t,c=z[:,:4].T
    ll=c==4
    near=hav(x,y,*NOMINAL)<=15
    return dict(land=ll,land20=ll&(t>=TEND-20),land7=ll&(t>=TEND-7),ref15=ll&near,
                ref15_20=ll&near&(t>=TEND-20),ref15_7=ll&near&(t>=TEND-7),exit=c<0)
def one(engines,a,seed,model,south):
    p=params(a[:,-2],a[:,-1],SPLIT+T0,model,K=300,key=a[:,0])
    Z={'recorded':a[:,3:9]}
    for label,e in engines.items():
        z,_=e.positions(p,TEND-SPLIT,seed=seed+391,skip=SPLIT*4)
        Z[label]=z
    assert ((p[:,0]>=48.5)&(p[:,0]<=71.5)&(p[:,1]>=-30.5)&(p[:,1]<=-13.5)).all()
    results=[]
    flags={k:test(v) for k,v in Z.items()}
    sites={}
    for label,z in Z.items():
        base='recorded' if label=='global_replay' else 'coarse'
        r=dict(model=model,south=south,case=label,reference=base,n=len(p))
        for k,mask in flags[label].items():
            r[k]=mask.sum()
            r[k+'_both']=(mask&flags[base][k]).sum()
            r[k+'_censored']=(mask&flags[base]['exit']).sum()
        valid=(z[:,3]>=0)&(Z[base][:,3]>=0)
        r['both_in_domain']=valid.sum()
        r['endpoint_sum_km']=hav(z[valid,0],z[valid,1],Z[base][valid,0],Z[base][valid,1]).sum()
        results.append(r)
        for i in np.where(flags[label]['land'])[0]:
            sites[i]=True
    ids=sorted(sites)
    sites=pd.DataFrame(dict(model=model,south=south,key=a[ids,0].astype('i8'),x447=a[ids,-2],y447=a[ids,-1]))
    for label,z in Z.items():
        sites[label+'_code']=z[ids,3].astype('i4')
        sites[label+'_t']=z[ids,2]
        sites[label+'_km']=hav(z[ids,0],z[ids,1],*NOMINAL)
    return results,sites
def run(tag='main',jobs=4):
    eng=scenarios(jobs)
    df=pd.read_csv(HOME/f'reunion_{tag}.csv')
    out=[];sites=[]
    start=time.time()
    for row in df.itertuples():
        assert row.dt==.25 and row.K==300 and row.capture==1 and row.grid==100
        path=CACHE/f'run_{tag}'/f'{row.model}_{row.south:.2f}.npz'
        a=np.load(path)['nested']
        if len(a)==0:continue
        res,sel=one(eng,a,row.seed,row.model,row.south)
        out.extend(res);sites.append(sel)
        if row.south==40:print(tag,row.model,round(time.time()-start,2),flush=True)
    s=pd.DataFrame(out)
    s.to_csv(HOME/f'nested_{tag}.csv',index=False,float_format='%.7f')
    pd.concat(sites,ignore_index=True).to_csv(HOME/f'nested_hits_{tag}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    for sub in [s,s[s.model.isin(['wave20','wave10','extra10','extra20'])]]:
        q=sub.groupby('case').sum(numeric_only=True)
        q['mean_km']=q.endpoint_sum_km/q.both_in_domain
        print(q[['n','land','land_both','land20','land20_both','ref15_20','ref15_20_both','exit','mean_km']].round(4).to_string())
if __name__=='__main__':run(*sys.argv[1:])
