"""Additional particle tests after seeing the second-seed results. All are sensitivity scenarios."""
from aggregate import *
from exchange import SCALE
SITES=['east1','west1a','west1b','G1887','G1819','G1942','G2009','G2136','G2143','G2333','G2073','G2076','G2148']
TESTS={'repeat':{},'tight':dict(K=100),'loose':dict(K=500),'broad':dict(K=1000),'short':dict(dt=.125),
       'east':dict(bias=(.05,0)),'west':dict(bias=(-.05,0)),'north':dict(bias=(0,.05)),'south':dict(bias=(0,-.05))}
def task(e,field,a,case,n,seed,**settings):
    folder=CACHE/'stress';folder.mkdir(exist_ok=True)
    path=folder/f'{field}_{case}_{n}_{seed}.csv'
    if path.is_file():
        r=pd.read_csv(path)
        assert set(r.site)==set(a.site)
        return r
    bias=settings.pop('bias',(0.,0.))
    e0=e.water
    if any(bias):
        offset=np.rint(np.array(bias)/SCALE).astype('i2')
        assert np.max(abs(e0.astype('i4')))<26000
        e.water=np.ascontiguousarray(e0+offset)
    rows=[]
    for q in a.itertuples():
        x=np.full(n,q.lon);y=np.full(n,q.lat)
        for m in MAIN:
            z=run(e,x,y,m,start_key=int(q.id)*n,seed=seed,**settings)
            u=arrivals(z,n,True).iloc[0].to_dict()
            rows.append(dict(field=field,site=q.site,id=q.id,model=m,case=case,n=n,K=settings.get('K',250),dt=settings.get('dt',.25),
                      bias_e=bias[0],bias_n=bias[1],seed=seed,**u))
    e.water=e0
    f=pd.DataFrame(rows)
    f.to_csv(path.with_suffix('.tmp'),index=False)
    path.with_suffix('.tmp').replace(path)
    return f
def rare(n=100000,parts=30):
    e=engine('B15')
    a=pd.read_csv(ROOT/'targets.csv').query('site=="G2136"')
    r=[task(e,'B15',a,'rare',n,85170+i) for i in range(parts)]
    q=pd.concat(r,ignore_index=True)
    q.to_csv(ROOT/'single_hit.csv',index=False)
    print('rare',q.groupby('model')[['n','f1','f3','f4']].sum().to_string(),flush=True)
def main(n=30000,seed=481229):
    a=pd.read_csv(ROOT/'targets.csv').query('site in @SITES')
    assert len(a)==len(SITES)
    t=time.perf_counter();rows=[]
    rare()
    for k in FIELDS:
        e=engine(k)
        for label,kw in TESTS.items():
            q=task(e,k,a,label,n,seed,**kw)
            rows.append(q)
            print(k,label,len(rows),round(time.perf_counter()-t,1),flush=True)
        del e
    f=pd.concat(rows,ignore_index=True)
    f.to_csv(ROOT/'stress.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    by=[summary(part,a,n).assign(case=label) for label,part in f.groupby('case')]
    pd.concat(by,ignore_index=True).to_csv(ROOT/'stress_stats.csv',index=False,float_format='%.10g')
if __name__=='__main__':main()
