"""Background-displacement tests and crossmatch with earlier discoveries. Never infer aircraft probability."""
from survey import *
from proximity import base,sh,shapes,arcline,enrich,SHA
from geodata import phase1,environment
from geolocate import markers
import json
LILANI_SHA256='83cd1e4798908c0e036d9b7b4aaea5911c83e7078837b9610441de4b5b8909a6'
def prior_scan():
    path=HOME.parent/'phase2'/'sonar-scan.geojson'
    if not path.exists():
        import requests
        path=CACHE/'sonar-scan.geojson'
        if not path.exists():
            u=f'https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/{SHA}/layers/sonar-scan.geojson'
            r=requests.get(u,timeout=90);r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==LILANI_SHA256
            path.write_bytes(r.content)
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==LILANI_SHA256
    s=[]
    for f in json.loads(raw)['features']:
        a=f['properties']
        if a['kind']=='sonar-flag':
            x,y=f['geometry']['coordinates']
            s.append(dict(no=a['rank'],x=x,y=y,classification=a['label']))
    return pd.DataFrame(s)
def stock():
    data=pd.read_csv(CACHE/'metrics.csv.gz')
    p=pd.read_csv(CACHE/'pairs.csv.gz')
    if (CACHE/'pilot_metrics.csv.gz').is_file():
        pilot=pd.read_csv(CACHE/'pilot_metrics.csv.gz')
        assert pilot.drop(columns='npeak').equals(data.drop(columns='npeak'))
    assert len(data)==135542 and (p.pair>=FLOOR).all() and np.allclose(np.minimum(p.a,p.b),p.pair)
    assert ((p.east**2+p.north**2)<=1600).all()
    q=data.query("shift=='0'")
    assert q.npeak.sum()==len(p)
    assert p.groupby(['row','col','key']).size().max()==p.within.max()
    assert len(data[data['shift']=='common0'])*9+len(q)==len(data)
    print('checks completed',len(q),len(data),len(p),'over cap',sum(q.npeak>12),flush=True)
    return data,p
def reference(data):
    single=data.query("shift=='0'").groupby('key',as_index=False)[['pixels','npeak',*kcounts]].sum()
    single['eligible_sqkm']=single.pixels*.000025
    single.to_csv(HOME/'scan_summary.csv',index=False,float_format='%.6f')
    print(single.round(2).to_string(index=False))
    common=data[data['shift'].str.startswith('common')].copy()
    shifts=common.groupby(['key','shift'])[kcounts].sum().reset_index()
    total=common.groupby('shift')[kcounts].sum().reset_index()
    total['key']='all'
    all_counts=pd.concat([shifts,total],ignore_index=True)
    for k,q in all_counts.groupby('key'):
        assert len(q)==5 and q.n.nunique()==1
    all_counts.to_csv(HOME/'scan_shifts.csv',index=False)
    common['block']=(common.row//5)*1000+common.col//5
    rng=np.random.default_rng(704)
    out=[]
    for k,z in [('all',common)]+list(common.groupby('key')):
        g=z.groupby(['block','shift'])[kcounts].sum().unstack().sort_index(axis=1)
        a=g.values.reshape(len(g),len(kcounts),5)
        diff=a[:,:,0]-a[:,:,1:].mean(axis=2)
        assert not diff[:,-1].any() # n sorts after thresholds
        value=g.sum(axis=0)
        samples=rng.multinomial(len(g),np.full(len(g),1./len(g)),size=1000).astype('f')
        for j,label in enumerate(g.columns.get_level_values(0).unique()):
            if label=='n':continue
            observed=a[:,j,0].sum();zero=a[:,j,1:].mean(axis=1).sum()
            test=samples@diff[:,j]
            denom=np.maximum(1,samples@a[:,-1,0])
            lo,hi=np.percentile(test/denom*1.e4,[2.5,97.5])
            n=a[:,-1,0].sum()
            out.append(dict(key=k,threshold=label,n=n,blocks=len(g),observed=observed,shifted_mean=zero,
                            ratio=observed/zero if zero else np.nan,per10k=(observed-zero)*1.e4/n,p025=lo,p975=hi))
    pd.DataFrame(out).to_csv(HOME/'scan_bootstrap.csv',index=False,float_format='%.6f')
def coords(s):
    return np.column_stack(base.xy(s.x.to_numpy(),s.y.to_numpy()))
def thin(a,limit=12,d=100):
    b=a.query('within<=@limit').sort_values('pair',ascending=False,kind='stable').reset_index(drop=True)
    points=coords(b)
    chosen=[]
    for key,sub in b.groupby('key'):
        idx=sub.index.to_numpy()
        tree=cKDTree(points[idx])
        used=np.zeros(len(idx),bool)
        for j,i in enumerate(idx):
            if used[j]:continue
            chosen.append(i)
            used[tree.query_ball_point(points[i],d/1000.)]=True
    t=b.loc[sorted(chosen)].reset_index(drop=True)
    t.insert(0,'number',np.arange(1,len(t)+1))
    return t
def nearest(source,target,col):
    d,i=cKDTree(coords(target)).query(coords(source))
    return d*1000,target[col].to_numpy()[i]
def relate(t):
    original=controls().iloc[:43]
    labels=markers().query("id.str.startswith('GA_')",engine='python')
    known=prior_scan()
    z=t.copy()
    for key,target,col in [('GA',original,'name'),('review',labels,'id'),('lilani',known,'no')]:
        dist,index=nearest(z,target,col)
        z[key+'_m']=dist
        z[key+'_id']=np.where(dist<=(500 if key=='review' else 250),index.astype(str),'')
    z['within_key']=z.groupby('key').cumcount()+1
    z['pair_n']=z.groupby('key').pair.transform('size')
    enrich(z,ships=False)
    return z
def matches(t):
    ref=controls()
    f=prior_scan()
    ref=ref[['name','x','y','ref']].copy()
    f['name']='L'+f.no.astype(str);f['ref']=f.classification
    q=pd.concat([ref,f[ref.columns]],ignore_index=True)
    tree=cKDTree(coords(t))
    for radius in (75,150,300):
        sel=tree.query_ball_point(coords(q),radius/1000.)
        q['count'+str(radius)]=[len(x) for x in sel]
        ix=[min(x) if len(x) else -1 for x in sel]
        for val in ('number','pair','key'):q[val+str(radius)]=t.reindex(ix)[val].to_numpy()
    q.to_csv(HOME/'matches.csv',index=False,float_format='%.7f')
    print(q[q.ref.isin(['IOS-001','IOS-002'])].to_string(index=False),flush=True)
    print('Lilani',q.iloc[45:][['count75','count150','count300']].gt(0).sum().to_dict(),flush=True)
def background(t):
    # The strongest sites in each pair, plus sites nearest to the reference arc, for inspection.
    q=t[(t.within_key<=60)|(t.number<=120)|((t.arc_40000_nm<=5)&(t.within_key<=300))]
    rows=[]
    with ExitStack() as stack:
        r=phase1(stack)
        for s in q.itertuples():
            rows.append(dict(number=s.number,**environment(r,s.x,s.y)))
    z=q.merge(pd.DataFrame(rows),on='number')
    z.to_csv(HOME/'peak_context.csv',index=False,float_format='%.7f')
    print(z[['number','key','x','y','pair','a','b','arc_40000_nm','depth_m','slope_p90','GA_id','lilani_id']].head(8).round(4).to_string(index=False))
def main():
    a,b=stock()
    reference(a)
    t=relate(thin(b))
    t.to_csv(HOME/'peaks.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    print('de-duplicated',len(t))
    matches(t)
    background(t)
if __name__=='__main__':main()
