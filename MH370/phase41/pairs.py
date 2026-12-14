"""Construct close-start and chance-encounter series. Retain all exclusion flags."""
from encounters import *
from hourly import readhourly
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import ncx2
def labels():
    d=pd.DataFrame({k:read(k) for k in fields+['expno','DrogueCenterDepth','typebuoy']})
    d['typebuoy']=np.char.strip(d.typebuoy.to_numpy().astype(str))
    assert len(d.location_type.unique())==1 and d.location_type.iloc[0]==1
    df=pd.DataFrame({k:readhourly(k) for k in ['id','location_type','start_date','end_date','deploy_date']})
    z=d.merge(df,on='id',suffixes=('','_hourly'),how='left',validate='one_to_one')
    ok=z.location_type_hourly.notna()
    assert np.array_equal(z.id,d.id) and (z.loc[ok,'start_date']==z.loc[ok,'start_date_hourly']).all()
    z['gps']=np.where(ok,z.location_type_hourly,-1).astype(int)
    print('location system',z.gps.value_counts().to_dict(),'discrepant deployments',sum(abs(z.deploy_date-z.deploy_date_hourly)>86400))
    return z
def selection(q,t,x,y):
    near=q.query("age1<=4 and age2<=4 and (age1==0 or age2==0)").copy()
    assert not near.duplicated(['first','second']).any()
    near['sample']='start'
    first=q[q.dist<=1].drop_duplicates(['first','second'],keep='first')
    chance=first.loc[(first.age1>=28)&(first.age2>=28)].copy()
    # Require 7 days of aligned prior observations with at least one separation >10 km.
    a,b=chance.i.values,chance.j.values
    k=np.arange(-28,0)
    d1=a[:,None]+k;d2=b[:,None]+k
    prev=geodesic(x[d1]*.001,y[d1]*.001,x[d2]*.001,y[d2]*.001)
    valid=((t[d1]-t[a,None]==k)&(t[d2]-t[b,None]==k)).all(axis=1)
    chance['prior_max']=prev.max(axis=1)
    chance['prior7']=prev[:,0];chance['prior1']=prev[:,-4]
    held=chance[valid&(chance.prior_max>10)].copy()
    held['sample']='meeting'
    print('start',len(near),'chance',len(held),'from',len(chance))
    return pd.concat([near,held],ignore_index=True)
def split(d):
    fi=d['id1'].to_numpy();se=d['id2'].to_numpy()
    ids=np.unique(np.r_[fi,se])
    if not len(ids):return np.empty(0,dtype=int)
    graph=coo_matrix((np.ones(len(fi)),(np.searchsorted(ids,fi),np.searchsorted(ids,se))),shape=(len(ids),len(ids)))
    cc=connected_components(graph,directed=False)[1]
    return cc[np.searchsorted(ids,fi)]
def region(t):
    return dict(local=t.lon.between(80,103)&t.lat.between(-40,-30),
              SIO=t.lon.between(50,115)&t.lat.between(-45,-20),
              South=t.lat.between(-45,-20),global_all=np.ones(len(t),bool))
def prepare():
    z=labels()
    obs=pd.read_pickle(CACHE/'pairs.pkl')
    t,x,y=observations();e1=read('err_lat');e2=read('err_lon')
    s=read('drogue_status')
    assert np.all(np.isin(s,[0,1]))
    q=selection(obs,t,x,y)
    cut=np.cumsum(read('rowsize'))
    a=q.i.to_numpy();b=q.j.to_numpy()
    g=q['first'].to_numpy();h=q['second'].to_numpy()
    xx=x*.001;yy=y*.001
    # WGS84 midpoint, including cross-dateline pairs.
    az,_,ds=G.inv(xx[a],yy[a],xx[b],yy[b])
    mx,my,_=G.fwd(xx[a],yy[a],az,ds*.5)
    assert np.allclose(ds/1000,q.dist)
    def err(indices):
        return np.hypot(e1[indices]*111.2,e2[indices]*111.2*np.cos(np.deg2rad(yy[indices])))
    info={}
    for ident,l,r in zip(['1','2'],[g,h],[a,b]):
        for k,name in [('id','id'),('expno','exp'),('gps','gps'),('DrogueCenterDepth','depth'),('typebuoy','kind')]:
            info[name+ident]=z[k].to_numpy()[l]
        info['deploy_delay_day'+ident]=(t[r].astype('f8')*N-z.deploy_date.to_numpy()[l])/86400
        info['err'+ident]=err(r)
        info['drogue'+ident]=s[r]
        info['x'+ident]=xx[r];info['y'+ident]=yy[r]
    info['date']=pd.to_datetime(t[a].astype('i8')*N,unit='s')
    info['deploy_days']=np.abs(z.deploy_date.to_numpy()[g]-z.deploy_date.to_numpy()[h])/86400
    info['deploy_km']=geodesic(z.deploy_lon.to_numpy()[g],z.deploy_lat.to_numpy()[g],z.deploy_lon.to_numpy()[h],z.deploy_lat.to_numpy()[h])
    pairs=pd.DataFrame(dict(sample=q['sample'],lon=mx,lat=my,r0=ds/1000,age1=q.age1,age2=q.age2,**info))
    for k in ['prior_max','prior7','prior1']:pairs[k]=q[k]
    for k,v in region(pairs).items():pairs[k]=v
    pairs['fma']=pairs.date.dt.month.isin([2,3,4])
    pairs['deploy_match']=(pairs.deploy_days<=1)&(pairs.deploy_km<=1)
    pairs['exp_match']=pairs.exp1==pairs.exp2
    i=a[:,None]+np.arange(61);j=b[:,None]+np.arange(61)
    l=(i[:,-1]<cut[g])&(j[:,-1]<cut[h])
    valid=l.copy();valid[l]&=(t[i[l,-1]]-t[a[l]]==60)&(t[j[l,-1]]-t[b[l]]==60)
    pairs['complete']=valid
    i=i[valid];j=j[valid]
    assert np.all(t[i]==t[j]) and np.all(np.diff(t[i])==1)
    status=s[i]+s[j]
    pairs.loc[valid,'drogue_state']=np.where(status.min(axis=1)==2,'both',np.where(status.max(axis=1)==0,'none',np.where((status==1).all(axis=1),'mixed','change')))
    k0=i[:,-1];k1=j[:,-1]
    for k,idx in [('1',k0),('2',k1)]:
        pairs.loc[valid,'end_x'+k]=xx[idx];pairs.loc[valid,'end_y'+k]=yy[idx]
        pairs.loc[valid,'end_err'+k]=err(idx)
    r=geodesic(xx[i],yy[i],xx[j],yy[j])
    pair_speed=geodesic(xx[i[:,1:]],yy[i[:,1:]],xx[i[:,:-1]],yy[i[:,:-1]])/21.6
    other_speed=geodesic(xx[j[:,1:]],yy[j[:,1:]],xx[j[:,:-1]],yy[j[:,:-1]])/21.6
    for k in range(1,16):pairs.loc[valid,'r%d'%k]=r[:,k*4]
    pairs.loc[valid,'max_speed']=np.maximum(pair_speed.max(axis=1),other_speed.max(axis=1))
    pairs.loc[valid,'max_dist']=r.max(axis=1)
    pairs.loc[valid,'n_equal']=(r<.001).sum(axis=1)
    pairs.loc[valid,'min_day14_15']=r[:,-5:].min(axis=1)
    pairs.loc[valid,'max_day14_15']=r[:,-5:].max(axis=1)
    pairs['repeat_track']=pairs.n_equal>=30
    pairs['qc']=pairs.complete&~pairs.repeat_track&(pairs.max_speed<=3)
    # 250 square metres per second for EACH member. Per-axis relative variance in km^2.
    v=4*250*15*86400/1e6
    for k in [1,5,100,150]:pairs['plain_cdf%d'%k]=ncx2.cdf(k*k/v,2,pairs.r0.to_numpy()**2/v)
    local=pairs.SIO&pairs['sample'].eq('start')
    pairs[local].to_csv(HERE/'local.csv',index=False,float_format='%.9f')
    pairs.to_csv(HERE/'all.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    sub=pairs[pairs.r0<=1]
    print('within 1 km',sub.groupby('sample').agg({'id1':'size','complete':'sum','repeat_track':'sum','qc':'sum'}).to_string())
    print('regional',pairs.loc[local&(pairs.r0<=1)].groupby(['exp1','drogue_state']).agg({'id1':'size','r15':['min','median','max'],'qc':'sum'}).round(3).to_string())
    print('maxspeed above3',sum(sub.max_speed>3))
if __name__=='__main__':prepare()
