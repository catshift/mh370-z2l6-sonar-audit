"""Actual 3- and 4-float groups, at a common initial and final timestamp. No independent-pair assumption."""
from pairs import *
from itertools import combinations
def sets(q):
    # Enumerate sorted cliques of size 3 and 4 in each first-day, 1 km graph.
    for stamp,d in q.groupby('slot'):
        neighbours={}
        for a,b in zip(d.i,d.j):neighbours.setdefault(a,set()).add(b)
        for a,g in neighbours.items():
            for b in sorted(g):
                h=g&neighbours.get(b,set())
                for c in sorted(h):
                    yield (a,b,c)
                    for k in sorted(h&neighbours.get(c,set())):yield (a,b,c,k)
def families(records):
    labels,sequence=np.unique(records,return_inverse=True)
    v=sequence.reshape(records.shape)
    x=np.repeat(v[:,0],records.shape[1]-1);y=v[:,1:].ravel()
    graph=coo_matrix((np.ones(len(x)),(x,y)),shape=(len(labels),len(labels)))
    cc=connected_components(graph,directed=False)[1]
    return cc[v[:,0]]
def analyze():
    q=pd.read_pickle(CACHE/'pairs.pkl').query("age1<=4 and age2<=4 and dist<=1")
    c=list(sets(q))
    t,x,y=observations()
    s=read('drogue_status');ids=read('id');edges=read('rowsize').cumsum()
    depx=read('deploy_lon');depy=read('deploy_lat');dept=read('deploy_date')
    sets_out=[];records=[]
    for k in [3,4]:
        ix=np.array([v for v in c if len(v)==k])
        assert np.all(np.ptp(t[ix],axis=1)==0)
        b=np.searchsorted(edges,ix,side='right')
        start=np.r_[0,edges[:-1]][b]
        accepted=np.any(start==ix,axis=1)&(edges[b]>ix+60).all(axis=1)
        ix=ix[accepted];b=b[accepted]
        aligned=(t[ix+60]-t[ix]==60).all(axis=1)
        for u in range(61):aligned&=(s[ix+u]==1).all(axis=1)
        ix=ix[aligned];b=b[aligned]
        passes=np.ones(len(ix),bool)
        pairs=list(combinations(range(k),2))
        lengths=[];r0s=[];rdeps=[]
        for i,j in pairs:
            l,r=ix[:,i],ix[:,j]
            equal=np.zeros(len(ix))
            for u in range(61):equal+=((x[l+u]==x[r+u])&(y[l+u]==y[r+u]))
            passes&=equal<30
            lengths.append(geodesic(x[l+60]*.001,y[l+60]*.001,x[r+60]*.001,y[r+60]*.001))
            r0s.append(geodesic(x[l]*.001,y[l]*.001,x[r]*.001,y[r]*.001))
            rdeps.append(geodesic(depx[b[:,i]],depy[b[:,i]],depx[b[:,j]],depy[b[:,j]]))
        for i in np.unique(ix):
            z=i+np.arange(61)
            speed=geodesic(x[z[:-1]]*.001,y[z[:-1]]*.001,x[z[1:]]*.001,y[z[1:]]*.001)/21.6
            if speed.max()>3:passes&=(ix!=i).all(axis=1)
        slots=ix[passes];buoys=b[passes]
        r=np.array(lengths).T[passes];dep=np.max(np.array(rdeps).T[passes],axis=1);d0=np.max(np.array(r0s).T[passes],axis=1)
        assert d0.max()<=1.00001
        small3=np.min([np.max(r[:,[p for p,(i,j) in enumerate(pairs) if i in triple and j in triple]],axis=1) for triple in combinations(range(k),3)],axis=0)
        z=pd.DataFrame(dict(slot=t[slots[:,0]],lon=x[slots[:,0]]*.001,lat=y[slots[:,0]]*.001,
                 date=pd.to_datetime(t[slots[:,0]].astype('i8')*21600,unit='s'),max0=d0,minimum=r.min(axis=1),
                 maximum=r.max(axis=1),compact3=small3,deploy_km=dep,deploy_days=np.ptp(dept[buoys],axis=1)/86400))
        for w in range(k):z['id'+str(w+1)]=ids[buoys[:,w]]
        z['deploy_match']=(z.deploy_km<=1)&(z.deploy_days<=1)
        z['group']=families(buoys)
        assert not z.duplicated(['id'+str(w+1) for w in range(k)]).any()
        z.to_csv(HERE/f'groups{k}.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
        for region_name,condition in region(z).items():
            for flag in [False,True]:
                sub=condition&(z.deploy_match if flag else True)
                v=z.loc[sub].copy()
                if len(v):v['family']=families(buoys[sub])
                for threshold in [100,117.215,150]:
                    for near in [.25,1.,5.]:
                        test=(v.maximum>=threshold)&((v.minimum if k==3 else v.compact3)<=near)
                        records.append(dict(size=k,region=region_name,confirmed=flag,far=threshold,near=near,n=len(v),
                              groups=v.family.nunique() if len(v) else 0,events=int(test.sum()),
                              distinct=v.loc[test,'family'].nunique() if len(v) else 0))
    u=pd.DataFrame(records)
    u.to_csv(HERE/'groups.csv',index=False)
    print(u.query("confirmed==False and far==117.215").to_string(index=False))
if __name__=='__main__':analyze()
