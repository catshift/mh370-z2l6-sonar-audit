"""Conditional follow-up from previously named sites and from points in images.
No claim about what those markers represent. Dates are UTC."""
from errors import *
def sites():
    pts=pd.read_csv(ROOT.parent/'phase7/targets.csv')[['site','lon','lat']]
    add=pd.DataFrame([('A80',91.6927,-35.8888),('A83',89.2615,-37.4991),
                      ('S3493',92.99,-34.930),('S3415',93.975,-34.148),
                      ('S3774',88.915,-37.739)],columns=pts.columns)
    pts=pd.concat([pts,add],ignore_index=True)
    pts['arc_s'],pts['r_nm']=geo.offset(pts.lon.to_numpy(),pts.lat.to_numpy())
    return pts
def image():
    a=pd.read_csv(ROOT.parent/'phase7/tables.csv')
    a['lat']=np.where(a.swap,a.printed_lon,a.printed_lat)
    a['lon']=np.where(a.swap,a.printed_lat,a.printed_lon)
    a['site']=['P%d.%d'%(r.scene,r.object) for r in a.itertuples()]
    return a[['site','lon','lat','scene','object','rating']]
def deterministic():
    a=image()
    x,y=a.lon.values,a.lat.values
    t=15+4/24.
    out=[]
    sd=shapes()
    assert len(a)==70
    for field in FIELDS:
        for model,w in FLOWS.items():
            p=params(x,y,t,w)
            back,hr=engine(field).positions(p,-6.,h=-.25,stride=1)
            end,hf=engine(field).positions(p,37.,h=.25,stride=1)
            assert not (back[:,3].any() or end[:,3].any())
            h=np.concatenate([hr[:0:-1],hf])
            # D16: 15 d + 4 h + 2 h. Linearly interpolate to 06 UTC.
            ix=(DAYS-16)*4+24
            q=h[ix]*(2/3)+h[ix+1]/3
            chk=a.copy()
            chk['field']=field
            chk['model']=model
            for scheme,km in [('d',0.),('grow',15.)]:
                daily=shapes(km=km)
                z=np.array([hit(*q[j].T,daily[d]) if d in daily else np.zeros(len(a),bool) for j,d in enumerate(DAYS)])
                chk[scheme+'_before']=z[:5].sum(0)
                chk[scheme+'_on']=z[5].astype(int)
                chk[scheme+'_after']=z[6:].sum(0)
                chk[scheme+'_day']=[','.join(map(str,DAYS[b])) for b in z.T]
            out.append(chk)
    r=pd.concat(out,ignore_index=True)
    r.to_csv(ROOT/'photo_visits.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    print(r.groupby('scene').agg({k:'max' for k in r if k.endswith(('before','on','after'))}),flush=True)
def empirical(a,photo=False,copies=16384):
    base=15+4/24 if photo else T
    start=16 if photo else 1
    steps=148 if photo else 212
    out=[]
    for field in FIELDS:
        t=time.perf_counter()
        total={}
        rng=np.random.default_rng([SEED,5288,int(photo)])
        for l in range(0,copies,1024):
            n=min(1024,copies-l)
            p=params(np.tile(a.lon,n),np.tile(a.lat,n),base,FLOWS['low'])
            idx=draw(len(p),steps,28,rng)
            z,h=simulate(field,p,28,idx,steps,1,jobs=6)
            assert not z[:,3].any()
            if photo:
                r=h[:-1]*(2/3)+h[1:]/3
                dt=shapes()
                m=np.array([hit(*r[(d-16)*4].T,dt[d]) if d in dt and d>=16 else np.zeros(len(p),bool) for d in DAYS])
            else:m=encounter(h)
            def collect(key,v):
                if key not in total:total[key]=np.zeros(len(a),'i8')
                total[key]+=v.reshape(n,-1).sum(0,dtype='i8')
            collect('ever',m.any(0))
            collect('multiple',m.sum(0)>=2)
            collect('march27',m[:10].any(0))
            collect('later',m[10:].any(0))
            for d,x in zip(DAYS,m):collect(f'd{d}',x)
        row=a.copy()
        row['field']=field;row['n']=copies
        out.append(pd.concat([row,pd.DataFrame(total)],axis=1))
        print(field,photo,len(a)*copies,round(time.perf_counter()-t,2),flush=True)
    name='photo' if photo else 'site'
    q=pd.concat(out,ignore_index=True)
    q.to_csv(ROOT/(name+'_hits.csv'),index=False,float_format='%.8f')
    assert (q.ever<=q.n).all() and (q.ever<=q.march27+q.later).all()
    print((q.assign(frac=q.ever/q.n).groupby('site').frac.agg(['min','max'])).round(4).iloc[:9])
if __name__=='__main__':
    deterministic()
    empirical(image(),True,2048)
    empirical(sites())
