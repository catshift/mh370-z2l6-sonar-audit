"""Paired near-shore replays for the two confirmed outboard flaps."""
from wet import *
import copy
LABELS=('coarse','flow','waves','fine')
BASE=[f'{v}25_{w}' for v in ('wet','land') for w in (1,7,60)]
def one(eng,site,entries,model,seed):
    x,y,split,end,box=info(site)
    p=params(entries[:,1],entries[:,2],split+T0,model,K=300,key=entries[:,0])
    baseline={k:v.astype(bool) for k,v in zip(BASE,entries[:,3:].T)}
    out={name:{} for name in LABELS};best={}
    for name,e in eng.items():
        z,h=e.positions(p,61,h=.25,stride=1,seed=seed+391,skip=split*4)
        flags=events(z,h,site)
        flags['exit']=(z[:,3]<0)&(z[:,2]<end)
        if name=='coarse':best=flags
        d=out[name]
        for k,v in flags.items():
            d[k]=v.sum()
            d['paired_'+k]=(v&best[k]).sum()
            d['lost_domain_'+k]=(flags['exit']&best[k]).sum()
        for k,v in baseline.items():
            d['recorded_'+k]=v.sum()
            d['from_original_'+k]=(v&flags[k]).sum()
    return out
def generate(site,count=None):
    folder=CACHE/'wet'
    dest=CACHE/('paired_'+site);dest.mkdir(exist_ok=True)
    a=Engine('full',jobs=5)
    b=Engine(site,jobs=5)
    e={k:subset(a,b,j%2,j//2) for j,k in enumerate(LABELS)}
    t=time.time()
    work=pd.read_csv(HOME/'flaps.csv')
    if count is not None:work=work.iloc[:count]
    merged=[]
    for r in work.itertuples():
        file=f'{r.model}_{r.south:.2f}'
        path=dest/(file+'.csv')
        if path.exists():
            q=pd.read_csv(path)
        else:
            p=folder/(file+'.json')
            if not p.exists():continue
            data=[v for v in json.loads(p.read_text()) if v['site']==site][0]
            v=np.load(folder/(file+'_'+site+'.npz'))['entries']
            assert len(v)==data['regional'] and v.shape[1]==9
            assert all(v[:,3+i].sum()==data['inside_'+key] for i,key in enumerate(BASE))
            parts=[]
            for j in range(0,len(v),10000):
                w=v[j:j+10000]
                u=one(e,site,w,r.model,r.seed)
                parts.extend([dict(scenario=name,n=len(w),**s) for name,s in u.items()])
            if not parts:parts=[dict(scenario=name,n=0) for name in LABELS]
            q=pd.DataFrame(parts).groupby('scenario',as_index=False).sum()
            q['model']=r.model;q['south']=r.south;q['site']=site
            q.to_csv(path.with_suffix('.tmp'),index=False)
            path.with_suffix('.tmp').replace(path)
        merged.append(q)
        if len(merged)%20==0:print(site,len(merged),round(time.time()-t,1),flush=True)
    df=pd.concat(merged,ignore_index=True).fillna(0)
    totals=df.groupby('scenario')[['n','wet25_1','wet25_7','land25_60','paired_wet25_1','paired_wet25_7','paired_land25_60']].sum()
    print(site,len(merged),totals.to_string(),flush=True)
    if len(merged)==140:
        df.to_csv(HOME/f'paired_{site}.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    return df
if __name__=='__main__':
    for site in (sys.argv[1:] or ['kojani','bernache']):generate(site)
