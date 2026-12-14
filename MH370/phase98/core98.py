"""Partition registered single-image pixels using nominal line spacing. Never count this as cleared seabed."""
from swath98 import *
from scipy.ndimage import distance_transform_edt
from rasterio.features import rasterize
from affine import Affine
import json
def run():
    f82=ROOT/'phase82'
    idx=pd.read_csv(f82/'index.csv')
    shapes=json.loads((f82/'panels.geojson').read_text(encoding='utf8'))['features']
    panel={u['properties']['id']:u['geometry'] for u in shapes}
    rows=[]
    with rio.open(ga.tif('Go')) as src:
        a=src.transform
        for r in idx.itertuples():
            top,left=r.first_row,r.first_col
            h,w=r.last_row-top+1,r.last_col-left+1
            t=a*Affine.translation(left,top)
            v=src.read(1,window=rio.windows.Window(left,top,w,h))
            img=rasterize([panel[r.id]],out_shape=(h,w),transform=t)
            j,i=np.where(img)
            assert len(i)==r.pixels and np.all(v[j,i]==243)
            x=t.c+(i+.5)*t.a;y=t.f+(j+.5)*t.e
            mx,my=ga.scales(y)
            area=mx*my*abs(a.a*a.e)*1.e-6
            assert abs(area.sum()-r.km2)<1.e-8
            s,c=sc(x,y)
            mx,my=ga.scales(y.mean())
            dx=mx*t.a;dy=-my*t.e
            for mode in ['axis','plan']:
                d=np.abs(c-centre(s,mode))*1000
                for limit in [500,550,600,650,700,10000]:
                    ok=d<=limit
                    point=dict(x=np.nan,y=np.nan,radius=0.,disk50=0.,disk100=0.)
                    if ok.any():
                        mask=np.zeros((h,w),bool)
                        mask[j[ok],i[ok]]=True
                        dist=distance_transform_edt(np.pad(mask,1),sampling=(dy,dx))[1:-1,1:-1]-.5*np.hypot(dx,dy)
                        j0,i0=np.unravel_index(dist.argmax(),dist.shape)
                        point=dict(x=t.c+(i0+.5)*t.a,y=t.f+(j0+.5)*t.e,radius=dist.max(),
                              disk50=(dist>=50.).sum()*area.mean(),disk100=(dist>=100.).sum()*area.mean())
                        if limit>1000:assert abs(point['radius']-r.radius_m)<1.e-4
                    rows.append(dict(block=r.block,pair=r.pair,id=r.id,mode=mode,limit=limit,n=ok.sum(),area=area[ok].sum(),
                            rmin=d.min(),rmax=d.max(),**point))
    z=pd.DataFrame(rows)
    z.to_csv(P98/'split.csv',index=False,float_format='%.12g')
    g=z.groupby(['mode','limit','block']).agg(n=('n','sum'),area=('area','sum'),radius=('radius','max'),disk50=('disk50','sum'),disk100=('disk100','sum'))
    g.to_csv(P98/'blocks.csv',float_format='%.10g')
    print(g.loc[('axis',600)].round(5).to_string())
    print(z.groupby(['mode','limit']).agg(n=('n','sum'),area=('area','sum'),r=('radius','max'),disk50=('disk50','sum'),disk100=('disk100','sum')).round(4).to_string())
    print(z.query('mode=="axis" and limit==600').nlargest(6,'radius')[['id','block','area','x','y','radius']].round(6).to_string(index=False))
if __name__=='__main__':run()
