"""Lossless native-cell outlines, including holes. NOT surveyed bounds or crash targets."""
from later82 import *
from rasterio.features import shapes,rasterize
from affine import Affine
import json
from validation82 import exact
def collect():
    p=plates().set_index('id')
    events=pd.read_csv(P82/'held.csv').query('limit==.03')
    z=core.read('Go')
    alt=np.load(core.C80/'alt_Go.npz')['alt']
    q=z[(alt==0)&(z[:,3]>=9)]
    _,_,_,code=core.runs(q)
    rows=[];features=[]
    newest(REF82)
    with ga.ExitStack() as stack:
        fs=ga.opens(stack)
        t=fs['Go'].transform
        for no,r in enumerate(events.itertuples(),1):
            for name,side in [(r.a,'inner'),(r.b,'outer')]:
                a=p.loc[name]
                h=q[code==a.code]
                assert len(h)==a['count'] and np.all(h[:,2]==243)
                j,i=h[:,:2].T
                box=(int(i.min()),int(j.min()),int(i.max()),int(j.max()))
                l,b,e,d=box
                v=np.zeros((d-b+1,e-l+1),'u1')
                v[j-b,i-l]=1
                transform=t*Affine.translation(l,b)
                reg=sh.union_all([sh.make_valid(sh.geometry.shape(g)) for g,n in shapes(v,mask=v>0,transform=transform)])
                assert reg.is_valid and reg.geom_type in ('Polygon','MultiPolygon')
                g=sh.orient_polygons(reg)
                geo=json.loads(sh.to_geojson(g))
                assert np.array_equal(rasterize([geo],out_shape=v.shape,transform=transform),v)
                assert abs(g.area/abs(t.a*t.e)-len(i))<1.e-5
                rec=dict(id=name,sensor='Go',block=int(r.block),pair=no,side=side,value=243,
                    first_row=b,last_row=d,first_col=l,last_col=e,pixels=len(h),
                    km2=float(a.km2),strict_km2=float(a.km2_21),x=float(a.x),y=float(a.y),
                    radius_m=float(a.rad),exact_m=min(float(exact(k,a,f)[0]) for k,f in fs.items()),
                    centroid_x=float(a.cx),centroid_y=float(a.cy))
                features.append(dict(type='Feature',geometry=geo,properties=rec))
                rows.append(rec)
    a=pd.DataFrame(rows)
    assert len(a)==a.id.nunique()==30 and abs(a.km2.sum()-events.area.sum())<1e-6
    d=compare(a[['id','x','y']])
    a=a.merge(d[['id','u18_min','u18_max','caption','trace','sc_km','recent_km','recent_time','recent_kts',
               'armada_published','armada_all_speeds']],validate='1:1')
    a.to_csv(P82/'index.csv',index=False,float_format='%.10f')
    doc=dict(type='FeatureCollection',name='Go Phoenix 9x9 uniform cores (display only)',
             source='Derived from Geoscience Australia, Governments of Australia, Malaysia and the People’s Republic of China (2018), CC BY 4.0',
             features=features)
    (P82/'panels.geojson').write_text(json.dumps(doc,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf8')
    print(a.groupby('block').agg(km2=('km2','sum'),strict=('strict_km2','sum'),r=('radius_m','max'),r2=('exact_m','max'),
          pixels=('pixels','sum'),u18_min=('u18_min','min'),recent=('recent_km','min'),ship=('armada_published','min')).round(4))
    print(a[['km2','strict_km2','pixels']].sum())
    print(a.nlargest(6,'radius_m')[['id','x','y','radius_m','exact_m']])
if __name__=='__main__':collect()
