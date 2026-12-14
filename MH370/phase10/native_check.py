"""Check largest inscribed gaps against direct image pixels, web mask tiles and terrain."""
from core import *
import geodata as gd
import webcheck as wb
from contextlib import ExitStack
import concurrent.futures as cf,json
def tiles(q,z=14):
    tasks=[(p,wb.bounds(p,z)) for p in q.itertuples()]
    need=list(dict.fromkeys(k for p,keys in tasks for k in keys))
    print('tiles',len(need),flush=True)
    with cf.ThreadPoolExecutor(3) as pool:a=dict(zip(need,pool.map(wb.pull,need)))
    res=[]
    for p,keys in tasks:
        mx,my=wb.scales(p.y)
        total=0;on=0;closest=np.inf
        for k in keys:
            i,j=k[1:]
            lon=((np.arange(256)+.5)/256+i)/2**z*360-180
            lat=np.rad2deg(np.arctan(np.sinh(np.pi*(1-2*((np.arange(256)+.5)/256+j)/2**z))))
            d=np.hypot((lon-p.x)[None,:]*mx,(lat-p.y)[:,None]*my)
            core=d<=p.rad_m-12
            u=a[k]>=128
            total+=core.sum()
            on+=(core&u).sum()
            if u.any():closest=min(closest,d[u].min())
        res.append(dict(id=p.id,web_total=total,web_on=on,web_nearest=closest))
    return pd.DataFrame(res)
def main():
    a=pd.read_csv(ROOT/'inside15.csv.gz')
    q=a.query('rad_m>=25').copy()
    q['id']=q.full_id
    ref=st.table()
    assert q.id.nunique()==len(q) and not q.at_edge.any()
    g=st.Measure(0)
    r,area,inside=clipped(g,band(*FOCUS,-15,15))
    labels,n=st.label(r,True)
    rows=[];features=[]
    with gd.rio.Env(GDAL_CACHEMAX=400000000),ExitStack() as stack:
        raw=gd.opens(stack)
        d=gd.phase1(stack)
        for p in q.itertuples():
            geo=gd.order_polygon(gd.shape_of(r[labels==p.k],g.x,g.y))
            projected=sh.transform(geo,base.xy,interleaved=False)
            assert abs(projected.area/p.km2-1.)<.0001
            row=dict(id=p.id,dist2018_km=projected.distance(cov('OI18')),
                   distShip_km=projected.distance(cov('ship25')))
            row.update(gd.environment(d,p.x,p.y))
            row.update(gd.local_masks(raw,p))
            rows.append(row)
            meta={k:getattr(p,k) for k in ['id','km2','rad_m','s','r','x','y']}
            meta.update(kind='public 2014-2017 mosaic gap only',credit='Governments of Australia, Malaysia and the People’s Republic of China (2018). Derived mask. CC BY 4.0')
            features.append(dict(type='Feature',properties=meta,geometry=gd.mapping(geo)))
    (ROOT/'gaps.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=features),ensure_ascii=False,separators=(',',':')),encoding='utf8')
    v=q.merge(pd.DataFrame(rows),on='id',validate='one_to_one')
    v.to_csv(CACHE/'pre_native.csv',index=False,float_format='%.8f')
    v=v.merge(tiles(q),on='id',validate='one_to_one')
    v.to_csv(ROOT/'gaps_audit.csv',index=False,float_format='%.8f')
    print(v[['id','km2','x','y','rad_m','native_clear_m','depth_m','slope_deg','web_total','web_on']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':main()
