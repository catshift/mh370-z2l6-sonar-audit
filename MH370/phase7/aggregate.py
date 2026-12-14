"""Grid-only origin comparisons and selection for holdout-seed runs. No object identification."""
from forward import *
from exchange import engine
sys.path.insert(0,str(ROOT.parent/'phase6'))
import proximity as pr
FIELDS=['B15','B16','march','B23','DM','NRT','HY53','HY91']
STATS={'mean':lambda a:a.mean(axis=0),'median':lambda a:np.median(a,axis=0),
       'second':lambda a:np.sort(a,axis=0)[1],'worst':lambda a:a.min(axis=0)}
SCENES=[1,3,4]
def grids():
    f=pd.concat([pd.read_csv(ROOT/f'grid_{k}_250.csv.gz') for k in FIELDS],ignore_index=True)
    assert len(f)==len(FIELDS)*len(lattice())*4
    assert not f.duplicated(['id','model','field']).any()
    return f
def geo(a):
    d=a.copy()
    d['x']=d.lon;d['y']=d.lat
    q=pr.enrich(d,False)
    pts=sh.points(*pr.base.xy(d.lon.to_numpy(),d.lat.to_numpy()))
    d['atsb_km']=pr.signed(pts,pr.shapes('ATSB'))
    return q.drop(columns=['x','y'])
def matrix(data,keys,denom,models=MAIN,ids=SCENES,suffix=''):
    group=['field','id']
    cols=[f'f{k}'+suffix for k in ids]
    q=data[data.model.isin(models)].groupby(group)[['n',*cols]].sum()
    m=pd.MultiIndex.from_product([FIELDS,keys],names=group)
    q=q.reindex(m)
    assert (q.n==denom*len(models)).all()
    v=q[cols].to_numpy().reshape(len(FIELDS),len(keys),len(ids))/(len(models)*denom)
    assert ((v>=0)&(v<=1)).all()
    return v
def scores(m):
    return {'northeast':m[:,:,-1],'weakest':m.min(axis=2),'geomean':m.prod(axis=2)**(1/m.shape[2])}
def variants(data,keys,n):
    for label,mods,suffix in [('near5',MAIN,'_r5_5'),('passive',['passive'],''),('stokes',['stokes'],''),
                               ('wind12',['wind12'],''),('wind30',['wind30'],'')]:
        if label=='stokes' and not (data.model=='stokes').any():continue
        v=matrix(data,keys,n,mods,SCENES,suffix)
        yield label,scores(v)['geomean']
    for k in [1,3,4,0]:
        ids=[j for j in SCENES if j!=k] if k else [1,2,3,4]
        v=matrix(data,keys,n,MAIN,ids)
        yield ('omit'+str(k)) if k else 'all4',scores(v)['geomean']
def summary(data,locs,n,allrows=False):
    keys=locs.id.tolist()
    frame=locs.copy()
    m=matrix(data,keys,n)
    for name,mat in scores(m).items():
        for field,v in zip(FIELDS,mat):frame[field+'_'+name]=v
        for field,agg in STATS.items():frame[field+'_'+name]=agg(mat)
    alts={}
    for label,mat in variants(data,keys,n):
        for stat,agg in STATS.items():alts[stat+'_'+label]=agg(mat)
    frame=pd.concat([frame.reset_index(drop=True),pd.DataFrame(alts)],axis=1)
    return frame
def choose(frame):
    rows=[]
    for band in [0,25]:
        cond=frame.arc_20000_nm<=band if band else np.ones(len(frame),bool)
        for key in frame:
            if '_' not in key:continue
            field,metric=key.split('_',1)
            if field not in FIELDS+list(STATS):continue
            extra=metric not in ('northeast','weakest','geomean')
            if extra and field not in ('mean','second','median','worst'):continue
            n=3 if not extra and field in ('mean','second') else 1
            s=frame.loc[cond&(frame[key]>0)].sort_values([key,'id'],ascending=[False,True])
            for rank in range(1,n+1):
                if s.empty:break
                r=s.iloc[0]
                rows.append(dict(band=band,field=field,metric=metric,rank=rank,id=int(r.id),lon=r.lon,lat=r.lat,
                                 value=r[key],arc20=r.arc_20000_nm,edge=int(r.east in (-230,420) or r.north in (-340,280))))
                s=s[np.hypot(s.east-r.east,s.north-r.north)>=40]
    result=pd.DataFrame(rows)
    return result
def targets(first):
    ids=first.id.unique().tolist()
    d=lattice().set_index('id').loc[sorted(ids)].reset_index()
    d['site']=d.id.map(lambda i:f'G{i:04d}')
    a=pd.DataFrame([dict(id=10000+i,lon=x,lat=y,site=k) for i,(k,(x,y)) in enumerate(named().items())])
    return geo(pd.concat([d,a],ignore_index=True))
def initial():
    f=grids()
    g=summary(f,geo(lattice()),4096)
    g.to_csv(ROOT/'grid_stats.csv.gz',index=False,float_format='%.11g',compression=dict(method='gzip',mtime=0))
    q=choose(g)
    q.to_csv(ROOT/'choices.csv',index=False,float_format='%.11g')
    pts=targets(q)
    pts.to_csv(ROOT/'targets.csv',index=False,float_format='%.12g')
    assert not q.edge.any(),q[q.edge>0]
    print('selected',len(pts),len(q),flush=True)
    print(q.query('field in @STATS and metric in ["northeast","weakest","geomean"] and rank==1').round(5).to_string(index=False))
def replay(fields=FIELDS,n=100000,seed=73391,jobs=5):
    pts=pd.read_csv(ROOT/'targets.csv')
    folder=CACHE/'replica'
    folder.mkdir(exist_ok=True)
    t=time.perf_counter()
    rows=[]
    for field in fields:
        e=engine(field,jobs=jobs)
        for r in pts.itertuples():
            path=folder/f'{field}-{r.site}-{seed}-{n}.csv'
            if path.is_file():
                piece=pd.read_csv(path)
                assert (piece.id==r.id).all() and np.isclose(piece.lon,r.lon).all() and np.isclose(piece.lat,r.lat).all()
            else:
                parts=[]
                x,y=np.full(n,r.lon,float),np.full(n,r.lat,float)
                for m in list(FLOWS)[:4]:
                    z=run(e,x,y,m,seed=seed,start_key=int(r.id)*n)
                    u=arrivals(z,n,True).iloc[0].to_dict()
                    parts.append(dict(id=r.id,site=r.site,lon=r.lon,lat=r.lat,field=field,model=m,K=250,n=n,seed=seed,**u))
                piece=pd.DataFrame(parts)
                piece.to_csv(path.with_suffix('.tmp'),index=False,float_format='%.12g')
                path.with_suffix('.tmp').replace(path)
            assert len(piece)==4
            rows.append(piece)
        print('complete',field,len(rows),round(time.perf_counter()-t,2),flush=True)
        del e
    d=pd.concat(rows,ignore_index=True)
    assert not d.duplicated(['field','id','model']).any() and len(d)==len(pts)*4*len(FIELDS)
    d.to_csv(ROOT/'replica.csv.gz',index=False,float_format='%.12g',compression=dict(method='gzip',mtime=0))
    b=summary(d,pts,n)
    b.to_csv(ROOT/'replica_stats.csv',index=False,float_format='%.11g')
if __name__=='__main__':
    if 'replay' in sys.argv:replay()
    else:initial()
