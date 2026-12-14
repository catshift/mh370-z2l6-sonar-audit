"""Native 5 m cells inside an illustrative half-width. No navigational or survey status implied."""
from edge100 import *
from rasterio.features import shapes,rasterize
from affine import Affine
from scipy.ndimage import distance_transform_edt
import shapely as sh,json
def polygon(mask,t):
    pieces=[sh.make_valid(sh.geometry.shape(g)) for g,k in shapes(mask.astype('u1'),mask=mask,transform=t)]
    g=sh.orient_polygons(sh.union_all(pieces))
    assert g.is_valid and g.geom_type in ('Polygon','MultiPolygon')
    out=json.loads(sh.to_geojson(g))
    assert np.array_equal(rasterize([out],out_shape=mask.shape,transform=t),mask)
    assert abs(g.area/abs(t.a*t.e)-mask.sum())<1.e-5
    return out
def run():
    p=ROOT/'phase82'
    src=json.loads((p/'panels.geojson').read_text(encoding='utf8'))
    model=pd.read_csv(P98/'split.csv').query('mode=="axis" and limit==600').set_index('id')
    pairs=pd.read_csv(ROOT/'phase85'/'distances.csv')
    cases=[];new=[]
    with rio.open(ga.tif('Go')) as f:
        for h in src['features']:
            r=h['properties']
            g=h['geometry'];name=r['id'];ref=model.loc[name]
            top,left=r['first_row'],r['first_col']
            w=r['last_col']-left+1;b=r['last_row']-top+1
            t=f.transform*Affine.translation(left,top)
            base=rasterize([g],out_shape=(b,w),transform=t)
            j,i=np.where(base)
            assert len(j)==r['pixels']
            x,y=rio.transform.xy(t,j,i)
            s,c=sc(x,y)
            mx,my=ga.scales(y)
            area=mx*my*abs(t.a*t.e)/1.e6
            mx,my=ga.scales(y.mean())
            dx=mx*t.a;dy=-my*t.e
            z=pairs[(pairs.a==name)|(pairs.b==name)].iloc[0]
            mid=centre(s)
            assert (z.a==name)==(c.mean()<mid.mean())
            # Pairwise neighbouring red line offsets from the displayed pair midpoint.
            west=1000*z.c+z.L4_m;east=1000*z.c+z.L8_m
            axis=abs(c-mid)<=.600
            plan=abs(c-centre(s,'plan'))<=.600
            checks={'axis':axis,'plan':plan,'common':axis&plan,
                    'narrow_common':(abs(c-mid)<=.500)&(abs(c-centre(s,'plan'))<=.500)}
            if np.isfinite(west+east):checks['red']=(1000*c>=west+1000)&(1000*c<=east-1000)
            for case,ok in checks.items():
                mask=np.zeros(base.shape,bool)
                mask[j[ok],i[ok]]=True
                rec=dict(id=name,block=r['block'],pair=r['pair'],side='NW' if z.a==name else 'SE',case=case,
                     pixels=int(ok.sum()),km2=area[ok].sum(),radius_m=0.,x=None,y=None,centres100=0)
                if ok.any():
                    dist=distance_transform_edt(np.pad(mask,1),sampling=(dy,dx))[1:-1,1:-1]-.5*np.hypot(dx,dy)
                    j0,i0=np.unravel_index(dist.argmax(),dist.shape)
                    rec.update(radius_m=dist.max(),x=t.c+(i0+.5)*t.a,y=t.f+(j0+.5)*t.e,centres100=int((dist>=100).sum()))
                cases.append(rec)
                if case=='axis':
                    assert ok.sum()==ref.n and abs(rec['km2']-ref.area)<1e-8 and abs(rec['radius_m']-ref.radius)<1.e-5
                    if not ok.any():continue
                    assert np.all(f.read(1,window=rio.windows.Window(left,top,w,b))[mask]==243)
                    new.append(dict(type='Feature',properties={**rec,'limit_m':600,'usage':'image audit only'},
                         geometry=polygon(mask,t)))
    d=pd.DataFrame(cases)
    d.to_csv(P100/'cases.csv',index=False,float_format='%.12g')
    print(d.groupby(['case','block']).agg(pix=('pixels','sum'),area=('km2','sum'),r=('radius_m','max'),c100=('centres100','sum')).round(5))
    print(d.groupby('case').agg(pix=('pixels','sum'),area=('km2','sum'),r=('radius_m','max'),c100=('centres100','sum')).round(5))
    assert len(new)==26 and sum(f['properties']['pixels'] for f in new)==57446
    out=dict(type='FeatureCollection',name='Published Go Phoenix 9x9 cores within nominal 600 m, image checks only',
         source=src['source'],features=new)
    (P100/'within600.geojson').write_text(json.dumps(out,ensure_ascii=False,separators=(',',':'),allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':run()
