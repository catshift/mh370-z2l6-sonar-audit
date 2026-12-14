"""Validate relative AIS proxies against VOS reports and temporally matched DNB lights.
No physical scale is assigned to high-valued commercial cells.
"""
from density import *
sys.path.insert(0,str(D.parent/'phase21'))
import passes as pa
import scene as sn
from scipy.ndimage import gaussian_filter,map_coordinates
from functools import lru_cache
from scipy.stats import rankdata
BASE=(94.12879,5.36613)
def save(a,f):
    kw=dict(compression=dict(method='gzip',mtime=0)) if f.endswith('.gz') else {}
    a.to_csv(D/f,index=False,float_format='%.9g',**kw)
@lru_cache(None)
def load(k):
    with np.load(D/(k+'.npz')) as f:
        a=f['a'];x=f['x'];y=f['y']
    h=pd.read_csv(D/'sources.csv').set_index('layer').at[k,'grid_sha256']
    assert hashlib.sha256(a.tobytes()).hexdigest()==h
    assert a.min()>=0 and a.max()<2147483647
    assert np.max(abs(np.diff(x)-.005))<1.e-8 and np.max(abs(np.diff(y)+.005))<1.e-8
    return a,x,y
def proxy(k):
    v=load('commercial')[0]
    if k=='bounded':return np.log1p(np.minimum(100,v))
    if k=='all':return np.log1p(np.minimum(100,load('all')[0]))
    if k=='fish':return np.log1p(np.minimum(100,load('fish')[0]))
    if k=='occupied':return v>0
    if k=='large':return v>1000
    if k=='raw_log':return np.log1p(v)
    if k=='truncated':return np.log1p(np.where(v>1000,0,v))
    raise ValueError(k)
NAMES=['bounded','occupied','large','truncated','raw_log','all','fish']
@lru_cache(10)
def field(k,km=3.):
    v=proxy(k).astype(np.float32)
    if km==0:return v
    return gaussian_filter(v,sigma=[km/(.005*110.58),km/(.005*110.84)])
def loc(x,y):
    a,x0,y0=load('commercial')
    i=(y0[0]-y)/.005;j=(x-x0[0])/.005
    return np.broadcast_arrays(i,j)
def at(x,y,k='bounded',km=3.):
    i,j=loc(x,y)
    assert i.min()>=0 and i.max()<1800 and j.min()>=0 and j.max()<1900
    return map_coordinates(field(k,km),[i.ravel(),j.ravel()],order=1,mode='nearest').reshape(i.shape)
def compare(ref,values):
    return np.mean(ref>values)+.5*np.mean(ref==values)
def metrics(x,y):
    return np.stack([at(x,y,k) for k in NAMES],axis=-1)
def ship_check():
    p=pd.read_csv(D.parent/'phase25'/'geographic.csv.gz')
    p=p[p.ship&p.lon.between(90.2,98.2)&p.lat.between(1.8,9.2)&(p.ii==1)&~p.anonymous].copy()
    p['coast']=sn.shore(p.lon.to_numpy(),p.lat.to_numpy())
    p=p[p.coast>=40].drop_duplicates(['ident','time'])
    rows=[]
    azs=np.arange(0,360,5.)
    for r in p.itertuples():
        for km in [22.,50.,75.]:
            x,y,_=sn.G.fwd(*np.broadcast_arrays(r.lon,r.lat,azs,km*1000.))
            shore=sn.shore(x,y)
            m=(shore>=40)&(abs(shore-r.coast)<=50)
            if m.sum()<5:continue
            score=metrics(r.lon,r.lat)
            null=metrics(x[m],y[m])
            u=((score>null)+.5*(score==null)).mean(axis=0)
            rows.append(dict(row=r.row,ident=r.ident,km=km,lon=r.lon,lat=r.lat,n=m.sum(),**dict(zip(NAMES,u))))
    g=pd.DataFrame(rows)
    save(g,'vos.csv')
    print('VOS IDs, fixes',g.ident.nunique(),g.row.nunique())
    print(g.groupby('km')[NAMES].mean().round(3))
    print(g.groupby(['km','ident'])[NAMES].mean().groupby(level=0).mean().round(3))
    return g
def checks():
    a=pd.read_csv(D.parent/'phase22'/'bright.csv.gz')
    a=a[a.delta!=0].copy()
    b=pd.concat([pa.sources(d) for d in (D.parent/'phase21',D.parent/'phase22')])
    assert b.delta.is_unique
    rows=[];exposures=[]
    for f in b[b.delta!=0].itertuples():
        d=pa.read(f.id)
        yflag='prior2015' if f.id[5:9]<'2015' else 'later'
        sl=np.s_[2::5,2::5]
        keep=d['clean'][sl]&d['dark'][sl]&d['water'][sl]
        if not keep.any():continue
        i,j=np.where(keep)
        i=i*5+2;j=j*5+2
        x=d['x'][j];y=d['y'][i]
        coast=sn.shore(x,y)
        view=d['sample'][i,j].astype(int)
        cloud=d['cloud'][i,j]
        weights=25*sn.areas(y,d['trans'].a,d['trans'].e)
        values=metrics(x,y)
        rank=values[:,0]
        q=a[a.delta==f.delta]
        z=at(q.x.to_numpy(),q.y.to_numpy()) if len(q) else np.zeros(0)
        for clear in (False,True):
            sel=cloud==0 if clear else np.ones(len(i),bool)
            L=q.good.to_numpy(bool) if clear else np.ones(len(q),bool)
            bins=[0,.05,.25,.5,1.,1.5,2.,2.5,3.,3.5,4.,4.7]
            total,_=np.histogram(rank[sel],bins=bins,weights=weights[sel])
            n,_=np.histogram(z[L],bins=bins)
            for low,high,area,hits in zip(bins,bins[1:],total,n):
                exposures.append(dict(era=yflag,delta=f.delta,clear=clear,low=low,high=high,area=area,hits=hits))
        for r in q.itertuples():
            c=sn.shore(np.array(r.x),np.array(r.y))
            m=(abs(coast-c)<=50)&(abs(view-r.sample)<=100)&(cloud==r.cloud)
            if m.sum()<25:continue
            score=metrics(r.x,r.y)
            w=weights[m];v=values[m]
            qq=w@((score>v)+.5*(score==v))/w.sum()
            rows.append(dict(delta=f.delta,era=yflag,x=r.x,y=r.y,sample=r.sample,cloud=r.cloud,coast=c,
                peak=r.peak,snr=r.snr,n=m.sum(),**dict(zip(NAMES,qq))))
    g=pd.DataFrame(rows)
    e=pd.DataFrame(exposures)
    save(g,'matched.csv.gz')
    save(e,'exposure.csv.gz')
    print('lights',len(a),len(g))
    print(g.groupby('era')[NAMES].mean().round(3))
    print(g.groupby(['era','delta'])[NAMES].mean().groupby(level=0).mean().round(3))
    return g,e
def stats():
    v=load('commercial')[0]
    valid=load('all')[0]-v-load('fish')[0]
    assert valid.min()>=0
    rows=[]
    for k in ['commercial','all','fish']:
        u=load(k)[0]
        d={f'above_{lim}':int((u>lim).sum()) for lim in [0,10,100,500,1000,10000,1000000]}
        keep=(u[:,1:]>200000)&(u[:,:-1]>200000)
        dif=np.diff(u)[keep]
        rows.append(dict(name=k,number=u.size,maximum=u.max(),**d,n_pair=len(dif),
                          within1=(abs(dif)<=1).sum(),plus1=(dif==1).sum()))
    save(pd.DataFrame(rows),'distribution.csv')
    a=pd.read_csv(D/'matched.csv.gz')
    b=pd.read_csv(D/'vos.csv')
    out=[]
    for group,w,key in [('VOS',b,'ident'),('DNB',a,'delta')]:
        for label,z in w.groupby('km' if group=='VOS' else 'era'):
            for clear in ([False] if group=='VOS' else [False,True]):
                g=z[z.cloud==0] if clear else z
                t=g.groupby(key)[NAMES].mean()
                rows=t.to_numpy()
                # Cluster (callsign/night), conditional on at least one observation. No iid claim for adjacent dates.
                index=np.random.default_rng(370).integers(0,len(t),size=(4000,len(t)))
                interval=np.quantile(rows[index].mean(axis=1),[.025,.975],axis=0)
                for j,k in enumerate(NAMES):
                    out.append(dict(source=group,set=label,clear=clear,variable=k,rows=len(g),clusters=len(t),
                        pooled=g[k].mean(),avg_cluster=t[k].mean(),low=interval[0,j],high=interval[1,j]))
    g=pd.DataFrame(out)
    save(g,'metrics.csv')
    print(g[g.variable=='bounded'].round(4).to_string(index=False))
    d=pd.read_csv(D/'exposure.csv.gz')
    q=d.groupby(['era','clear','low','high'])[['hits','area']].sum().reset_index()
    q['per_Mkm2']=1.e6*q.hits/q.area.replace(0,np.nan)
    save(q,'rates.csv')
if __name__=='__main__':
    if 'summary' not in sys.argv:ship_check();checks()
    stats()
