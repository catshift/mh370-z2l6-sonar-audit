"""Publish georeferenced geometry of publicly blank mosaic regions. Add terrain and source checks."""
from voids import *
from rasterio.features import shapes as polygonize
from affine import Affine
from shapely.geometry import mapping,shape
from shapely.ops import unary_union
from study import opens,window,strength,usable
from xml.etree import ElementTree as ET
from contextlib import ExitStack
import pyproj
MERC=pyproj.Transformer.from_crs(4326,3857,always_xy=True)
def shape_of(runs,x,y):
    z,l,t=component(runs)
    a=Affine(step,0,x[l]-step*.5,0,-step,y[t]+step*.5)
    pieces=[shape(g) for g,v in polygonize(z,mask=z>0,connectivity=4,transform=a) if v]
    geo=unary_union([sh.make_valid(q) if not q.is_valid else q for q in pieces])
    if geo.geom_type=='GeometryCollection':
        geo=unary_union([q for q in sh.get_parts(geo) if q.area])
    assert sh.is_valid(geo) and geo.geom_type in ('Polygon','MultiPolygon')
    return geo
def bathy_path():
    return next((HOME.parent/'phase2').glob('Southern*.tif'))
def phase1(stack):
    return (stack.enter_context(rio.open(bathy_path())),stack.enter_context(rio.open(CACHE/'phase1'/'mbes.tif')))
def square(r,x,y,R):
    assert r.crs.to_epsg()==3857
    a,b=MERC.transform(x,y)
    i,j=r.index(a,b)
    step0=r.res[0]*np.cos(np.deg2rad(y))
    n=int(np.ceil(R/step0))+1
    win=rio.windows.Window(j-n,i-n,2*n+1,2*n+1)
    assert i>=n and j>=n and r.width>j+n and r.height>i+n
    z=r.read(1,window=win,masked=True).astype('f').filled(np.nan)
    east=(r.transform.c+(np.arange(j-n,j+n+1)+.5)*r.res[0]-a)*np.cos(np.deg2rad(y))
    north=(r.transform.f-(np.arange(i-n,i+n+1)+.5)*r.res[1]-b)*np.cos(np.deg2rad(y))
    return z,east,north,step0
def environment(r,x,y,R=1000):
    z,e,n,st=square(r[0],x,y,R)
    d=np.hypot(e[None,:],n[:,None])
    dz=np.gradient(z)
    slope=np.rad2deg(np.arctan(np.hypot(*dz)/st))
    z0=-z[d<=R]
    i,j=np.unravel_index(d.argmin(),d.shape)
    v=slope[d<=R]
    w,u,l,spacing=square(r[1],x,y,R)
    t=np.hypot(u[None,:],l[:,None])
    mb=w[t<=R]
    local=w[t<=100]
    rank=(mb[np.isfinite(mb)]<=np.nanmedian(local)).mean() if np.isfinite(local).any() else np.nan
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=RuntimeWarning)
        return dict(depth_m=-float(z[i,j]),relief_m=np.nanmax(z0)-np.nanmin(z0),
                    slope_deg=slope[i,j],slope_p90=np.nanpercentile(v,90),slope_max=np.nanmax(v),steep_frac=np.nanmean(v>15),
                    depth_share=np.isfinite(z0).mean(),mbes_share=np.isfinite(mb).mean(),mbes_near=np.nanmedian(local),
                    mbes_context=np.nanmedian(mb),mbes_rank=rank)
def local_masks(raw,p):
    r=int(np.ceil((p.rad_m+400)/5))*5
    n=r//5
    i=np.arange(-n,n+1)*5
    d=np.hypot(i[None,:],i[:,None])
    a=d<=p.rad_m-10
    b=(d>p.rad_m+30)&(d<p.rad_m+350)
    counts={}
    # Direct distance to native pixel footprints, including resampling pinholes.
    mx,my=scales(p.y)
    nearest=[]
    for k,f in raw.items():
        z=window(f,p.x,p.y,R=r)
        g=z[a]
        counts.update({f'{k}_visible':usable(g).mean(),f'{k}_ring':usable(z[b]).mean(),
                       f'{k}_zero':(g==0).mean(),f'{k}_other':(g==256).mean()})
        t=f.transform
        y0,x0=f.index(p.x,p.y)
        nx=int(np.ceil(r/(mx*t.a)))+2
        ny=int(np.ceil(r/(my*-t.e)))+2
        i=np.arange(x0-nx,x0+nx+1);j=np.arange(y0-ny,y0+ny+1)
        q=usable(readij(f,i,j))
        if q.any():
            u=np.maximum(0,np.abs(t.c+(i+.5)*t.a-p.x)-t.a*.5)*mx
            v=np.maximum(0,np.abs(t.f+(j+.5)*t.e-p.y)+t.e*.5)*my
            dist=np.sqrt((np.square(v[:,None])+np.square(u[None,:]))[q].min())
            nearest.append((dist,k))
    dist,layer=min(nearest)
    assert dist<r
    counts.update(native_clear_m=dist,limiting=layer)
    return counts
def order_polygon(geo):return sh.orient_polygons(geo,exterior_cw=False)
def output():
    s=pd.read_csv(HOME/'void_sensitivity.csv').query('rad_m>=95').copy()
    rows=[];features=[]
    g,km2,x,y,n=runs_by_id()
    with rio.Env(GDAL_CACHEMAX=400000000),ExitStack() as stack:
        raw=opens(stack)
        r=phase1(stack)
        for p in s.itertuples():
            geo=order_polygon(shape_of(g[p.code],x,y))
            scaled=sh.transform(geo,base.xy,interleaved=False)
            assert abs(scaled.area/p.km2-1.)<.0001
            # Distances of points of maximum clearance versus full intersected areas can differ.
            d=dict(id=p.id,OI18_inside=scaled.intersection(shapes('OI18')).area/scaled.area,
                   ship25_inside=scaled.intersection(shapes('ship25')).area/scaled.area,
                   OI18_buffer2_inside=scaled.intersection(shapes('OI18').buffer(2)).area/scaled.area,
                   OI18_nearest_km=scaled.distance(shapes('OI18')),ship25_nearest_km=scaled.distance(shapes('ship25')))
            d.update(environment(r,p.x,p.y))
            d.update(local_masks(raw,p))
            rows.append(d)
            prop={k:getattr(p,k) for k in ['id','km2','rad_m','min_radius_m','arc_40000_nm','arc_20000_nm','arc_0_nm','x','y','cx','cy','OI18_km']}
            prop.update(kind='blank in 2014-2017 public display mosaics',credit='Governments of Australia, Malaysia and the People’s Republic of China (2018). Derived mask. CC BY 4.0')
            features.append(dict(type='Feature',properties=prop,geometry=mapping(geo)))
    q=pd.DataFrame(rows)
    q.to_csv(HOME/'void_terrain.csv',index=False,float_format='%.7f')
    data=dict(type='FeatureCollection',name='MH370 visible mosaic gaps; actual survey status unknown',features=features)
    (HOME/'voids.geojson').write_text(json.dumps(data,ensure_ascii=False,separators=(',',':')),encoding='utf8')
    report=s.merge(q,on='id').merge(pd.read_csv(HOME/'webcheck14.csv')[['id','web_min','web_core']],on='id')
    report.to_csv(HOME/'void_audit.csv',index=False,float_format='%.7f')
    print(report.query('rad_m>=150')[['id','km2','depth_m','relief_m','slope_p90','mbes_share','web_min','OI18_inside','OI18_nearest_km','ship25_nearest_km']].round(3).to_string(index=False))
    print(q[[k for k in q if k.endswith('_visible')]].max())
    return report
if __name__=='__main__':output()
