"""Test corresponding monthly sums, search ship controls, separate historical GFW v3 product."""
from paired import *
from pyproj import Geod
import io,zlib
G=Geod(ellps='WGS84')
def ref(ymd):
    fname='fleet-daily-csvs-100-v3-'+ymd+'.csv'
    root=HERE.parent/'phase43'
    key=pd.read_csv(root/'members_2020_extra.csv').query('member==@fname').sha256.item()
    b=zlib.decompress((root/'.cache'/(fname+'.deflate')).read_bytes(),-15)
    assert a.sha256(b).hexdigest()==key
    t=pd.read_csv(io.BytesIO(b))
    t['ix']=np.rint(t.cell_ll_lon*100).astype(int)
    t['iy']=np.rint(t.cell_ll_lat*100).astype(int)
    return t
def verify():
    compare=pd.read_csv(HERE/'compare.csv')
    print(compare[compare.n1>0].groupby('kind').agg({'same':['size','sum'],'n1':'sum'}))
    bars=[]
    queries={**dict(request_set()),**dict(tests())}
    for d in ['2020-03-06','2020-03-07','2020-03-08']:
        sid=getday(d)
        t=ref(d)
        t['c']=(t.ix+18000)//256
        t['r']=(8999-t.iy)//256
        for k in queries:
            if not k.startswith('ais_'+str(sid)+'_'):continue
            r,c=map(int,k.split('_')[2:])
            p=t[(t.r==r)&(t.c==c)].groupby(['ix','iy'])[['hours','fishing_hours']].sum()
            points_gfw=points(sid,r,c)
            g=points_gfw.assign(ix=np.floor(points_gfw.lon*100).astype(int),iy=np.floor(points_gfw.lat*100).astype(int)).set_index(['ix','iy']).h
            x=p.reindex(g.index)
            bars.append(dict(id=k,date=d,r=r,c=c,raw=len(g),v3=len(p),v3_active=(p.fishing_hours>0).sum(),both=x.hours.notna().sum(),
                overlap_fish=(x.fishing_hours>0).sum(),exact_presence=np.isclose(x.hours,g,atol=.00011).sum(),exact_fishing=np.isclose(x.fishing_hours,g,atol=.00011).sum(),
                tile_hours=g.sum(),v3_hours=p.hours.sum(),v3_fishing=p.fishing_hours.sum()))
    b=pd.DataFrame(bars)
    b.to_csv(HERE/'cross_product.csv',index=False,float_format='%.6f')
    print(b[['raw','v3','v3_active','both','overlap_fish','exact_presence','exact_fishing']].sum().to_dict())
def campaign():
    # Load only the track reader before resetting its module-level shared dependencies.
    sys.path.insert(0,str(HERE.parent/'phase34'))
    from tracks import raw as fixes
    d=fixes(2)
    d=d[(d.utc>='2025-03-15')&(d.utc<'2025-03-28')].copy()
    a.LOC=HERE;a.CACHE=HERE/'.cache'
    m=raw(a.get('mar25_49_106'))[0].astype('float64')
    q=np.stack([raw(a.get(key(getday(k),49,106)))[0] for k in DATES])
    summed=np.nansum(q.astype('float64'),axis=0)
    err=abs(summed-np.nan_to_num(m))
    print('month max error',err.max(),'n',np.sum(m>0),'hours',np.nansum(m))
    assert err.max()<1e-4
    rows=[]
    for k,p in d.groupby(d.utc.dt.date):
        x=p.lon.to_numpy();y=p.lat.to_numpy();sid=getday(k)
        selected=(x>=91.36)&(x<93.92)&(y<=-35.44)&(y> -38)
        r=points(sid,49,106)
        if len(r):
            D=G.inv(*[z.copy() for z in np.broadcast_arrays(x[:,None],y[:,None],r.lon.to_numpy(),r.lat.to_numpy())])[2]/1e3
            dist=D.min(axis=1)
        else:dist=np.full(len(x),np.inf)
        # daily coverage lower-bound check by retaining only points at least 10 km inside the frame
        inside=(x>=91.49)&(x<=93.79)&(y<=-35.54)&(y>=-37.9)
        rows.append(dict(date=k,slice_id=sid,total=len(p),within_tile=selected.sum(),interior10=inside.sum(),cells=len(r),
                  n10=(inside&(dist<=10)).sum(),n2=(inside&(dist<=2)).sum(),nearest=(np.min(dist[inside]) if inside.any() and len(r) else np.nan)))
    o=pd.DataFrame(rows)
    o.to_csv(HERE/'leg.csv',index=False,float_format='%.6f')
    print(o[['total','within_tile','interior10','n10','n2']].sum().to_dict(),o.nearest.min())
if __name__=='__main__':verify();campaign()
