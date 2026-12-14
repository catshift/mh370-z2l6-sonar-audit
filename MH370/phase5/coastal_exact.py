"""Restart with full precision, record shared support, endpoint loss and distances.
The original regional entries use float32 history snapshots. Recover double positions
from the seed and original float64 integrator, then re-run the same scenarios.
"""
from coastal_replay import *
SAMPLES=(1,3,7,14,30,60)
EDGES=np.array([0,.1,.5,1,2,5,10,20,25,30,40,50,75,100,125,150,200,250,300,400,500,600,800,1000,1500,2000,np.inf])
def recover(a,site,r,v):
    split=info(site)[2]
    pp=start(r.south,r.n,0,r.model,r.seed)
    ii=(v[:,0]-pp[0,-1]).astype(int)
    p=pp[ii]
    assert np.array_equal(p[:,-1],v[:,0])
    z,_=a.positions(p,split,seed=r.seed+391)
    assert np.array_equal(z[:,:2].astype('f').astype('d'),v[:,1:3]) and not (z[:,3]!=0).any()
    assert np.allclose(z[:,2],split+T0,atol=1.e-10,rtol=0.)
    v=v.copy();v[:,1:3]=z[:,:2]
    return v
def run_all(site,count=None):
    root=CACHE/('exact_'+site)
    root.mkdir(exist_ok=True)
    a=Engine('full',jobs=7);b=Engine(site,jobs=7)
    engines={k:subset(a,b,j%2,j//2) for j,k in enumerate(LABELS)}
    split=info(site)[2];end=info(site)[3]
    work=pd.read_csv(HOME/'flaps.csv')
    if count is not None:work=work.iloc[:count]
    stack=[];hist=[];t=time.time()
    for r in work.itertuples():
        name=f'{r.model}_{r.south:.2f}';path=root/(name+'.npz')
        if path.is_file():
            raw=np.load(path);v=raw['exact']
        else:
            v=np.load(CACHE/'wet'/(name+'_'+site+'.npz'))['entries']
            if len(v):v=recover(a,site,r,v)
            np.savez_compressed(path,exact=v)
        config=dict(site=site,model=r.model,south=r.south)
        done=root/(name+'.json')
        if done.is_file():ans=json.loads(done.read_text())
        else:
            cases=[];dist=[]
            for i in range(0,len(v),15000):
                part=v[i:i+15000]
                p=params(part[:,1],part[:,2],split+T0,r.model,K=300,key=part[:,0])
                for tag,g in engines.items():
                    z,h=g.positions(p,61,h=.25,stride=1,seed=r.seed+391,skip=split*4)
                    flags=events(z,h,site)
                    flags['exit']=(z[:,3]<0)&(z[:,2]<end)
                    if tag=='coarse':
                        h0,z0,first=h,z,flags
                    d=dict(scenario=tag,n=len(part))
                    for key in BASE:
                        f=flags[key];old=first[key]
                        ok=(~flags['exit'])&(~first['exit'])
                        # Recording a contact or visiting earlier may precede later exit.
                        d[key]=int(f.sum());d['paired_'+key]=int((old&f).sum())
                        d['origin_'+key]=int(part[:,3+BASE.index(key)].sum())
                        d['delta_'+key]=int((part[:,3+BASE.index(key)].astype(bool)!=f).sum())
                        for label,mask in [('common',f&ok),('base_common',old&ok),('both_common',old&f&ok),
                                           ('not_seen_before_exit',old&~f&flags['exit']),('north',old&~f&flags['exit']&(z[:,3]==-4))]:
                            d[label+'_'+key]=int(mask.sum())
                    d['exit']=int(flags['exit'].sum())
                    d['shared']=int((~first['exit']&~flags['exit']).sum())
                    cases.append(d)
                    if tag!='coarse':
                        for w in SAMPLES:
                            u=h0[4*w];q=h[4*w]
                            km=hav(u[:,0].astype('d'),u[:,1].astype('d'),q[:,0].astype('d'),q[:,1].astype('d'))
                            pts=np.histogram(km[np.isfinite(km)],bins=EDGES)[0]
                            dist.append(dict(day=w,scenario=tag,n=len(q),afloat=int(pts.sum()),**{f'b{j:02d}':int(z) for j,z in enumerate(pts)}))
            ans=dict(cases=cases,dist=dist);done.write_text(json.dumps(ans))
        for section,dest in [('cases',stack),('dist',hist)]:dest.extend(config|row for row in ans[section])
        if (r.Index+1)%10==0:print(site,r.Index+1,round(time.time()-t,1),flush=True)
    def table(data,opt):
        return pd.DataFrame(data).groupby(['site','model','south','scenario']+opt,as_index=False).sum()
    c=table(stack,[]);h=table(hist,['day'])
    summary=c.groupby('scenario').sum(numeric_only=True)
    print(summary[['n','wet25_1','paired_wet25_1','delta_wet25_1','land25_60','paired_land25_60','delta_land25_60']].to_string())
    if len(work)==140:
        for stem,df in [('exact',c),('path_separation',h)]:
            df.to_csv(HOME/f'{stem}_{site}.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
if __name__=='__main__':
    for site in (sys.argv[1:] or ['kojani','bernache']):run_all(site)
