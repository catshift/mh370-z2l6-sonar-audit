"""Rebuild the adaptive endpoint pool used as a source measure, with ancestry diagnostics."""
from physics104 import *
from scipy.stats import qmc
from time import perf_counter
import scipy
def restore(kind,seed_offset=0,goal=240,capture=False):
    recover=kind=='b'
    seed=20260308+101*(3 if recover else 2)+seed_offset
    rng=np.random.default_rng(seed)
    limits=[(-3,5.5),(89.5,97.5),(172,202),(.76,.86),(300,400 if recover else 410)]
    if recover:limits.append((180,260))
    limits.extend([(15,19),(-90,90)])
    low,high=np.array(limits).T
    start=perf_counter()
    p=qmc.scale(qmc.LatinHypercube(len(low),seed=seed).random(40000),low,high)
    def batch(p,dt):
        parts=[predict(p[j:j+10000],dt,goal) for j in range(0,len(p),10000)]
        return [np.concatenate(k) for k in zip(*parts)]
    score0,lat,mask=batch(p,.08)
    ancestry=np.repeat(np.arange(len(p))[:,None],9,axis=1)
    hist=[]
    for k in range(8):
        use=np.flatnonzero(mask)
        if len(use)<200:use=np.arange(len(p))
        a=[use[np.argsort(score0[use])[:250]]]
        for south in range(-37,-27):
            band=use[(lat[use]>=south)&(lat[use]<south+1)]
            a.append(band[np.argsort(score0[band])[:35]])
        refs=np.concatenate(a)
        ix=refs[np.sort(np.unique(refs,return_index=True)[1])]
        parents=p[ix]
        record=dict(kind=kind,seed=seed,goal=goal,round=k,n=len(p),feas=mask.sum(),best=score0[use].min(),
             elite=len(ix),roots=len(np.unique(ancestry[ix,0])))
        hist.append(record)
        links=rng.integers(0,len(ix),15000)
        noise=rng.normal(0.,(high-low)*(.14*.62**k),size=(15000,len(low)))
        children=np.clip(parents[links]+noise,low,high)
        score1,lat1,mask1=batch(children,.08 if k<5 else .05)
        other=ancestry[ix[links]].copy()
        other[:,k+1:]=(40000+k*15000+np.arange(len(children)))[:,None]
        ancestry=np.vstack((ancestry[ix],other))
        p=np.vstack((parents,children))
        score0=np.r_[score0[ix],score1];mask=np.r_[mask[ix],mask1];lat=np.r_[lat[ix],lat1]
        if k in [0,3,7]:print(kind,seed,goal,k,'parents',len(ix),'sec',round(perf_counter()-start,2),flush=True)
    ix=np.flatnonzero(mask&(score0<=26))
    n=len(ix)
    if n<200:ix=np.argsort(score0)[:200]
    if n>3000:
        take=ix[np.argsort(score0[ix])]
        ix=np.r_[take[:1500],rng.choice(take[1500:],1500,replace=False)]
        if capture:
            assert recover and goal==240 and seed_offset==0
            np.savez_compressed(C104/'last.npz',take=take,p=p,ancestry=ancestry,score=score0,ix=ix)
            return
    best=p[ix]
    r=predict(best,.025,goal,True)
    r['id']=np.arange(len(ix));r['kind']=kind;r['seed']=seed;r['goal']=goal
    r['pool']=n;r['sorted']=np.arange(len(ix))<1500 if n>3000 else False
    r['recover_fl']=best[:,5] if recover else best[:,4]
    r['ld']=best[:,-2];r['turn']=best[:,-1]
    for j,key in enumerate(['lat0','lon0','track','mach','fl']):r[key]=best[:,j]
    for j in range(9):r['parent'+str(j)]=ancestry[ix,j]
    r['viable']=r.ok&(r.chi2_red<=2)&r.end_lat.between(-36.5,-28)
    print('viable',r.viable.sum(),'of',n,'roots',r.loc[r.viable,'parent0'].nunique(),flush=True)
    q=r[r.viable].copy()
    if goal==240 and seed_offset==0:
        truth=endpoints()
        truth=truth[truth.model_class.str.startswith('class2'+kind)]
        print('reference',len(truth),flush=True)
        if len(truth)==len(q):
            for key in ['end_lat','end_lon','arc7_lat','arc7_lon','fuel_margin_kg','chi2_red']:
                print(key,abs(truth[key].values-q[key].values).max(),flush=True)
    f=C104/f'{kind}_{goal}_{seed_offset}'
    r.to_csv(f.with_suffix('.csv.gz'),index=False,float_format='%.16g',compression=dict(method='gzip',mtime=0))
    pd.DataFrame(hist).to_csv(C104/(f.name+'_trace.csv'),index=False,float_format='%.12g')
    print('done',kind,seed_offset,goal,round(perf_counter()-start,2),scipy.__version__,np.__version__,flush=True)
    return r
def pair(offset=0,goal=240):
    return pd.concat([pd.read_csv(C104/f'{k}_{goal}_{offset}.csv.gz') for k in 'ab'],ignore_index=True)
if __name__=='__main__':
    for a in (sys.argv[1:] or ['ab:240:0']):
        kind,goal,offset=a.split(':')
        for k in kind:restore(k,int(offset),int(goal))
