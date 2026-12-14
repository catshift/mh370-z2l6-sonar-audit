"""Round-trip the rest of the 243 core cells, including areas with a second public layer."""
from margins102 import *
sys.path.insert(0,str(ROOT/'phase100'))
from export100 import polygon
from affine import Affine
from rasterio.features import rasterize
import json
def run():
    p=groups()
    src=json.loads((ROOT/'phase82'/'panels.geojson').read_text(encoding='utf8'))
    features=[];stats=[]
    with rio.open(ga.tif('Go')) as f:
        t=f.transform
        known=[]
        for feat in src['features']:
            r=feat['properties']
            i,j=r['first_col'],r['first_row']
            shape=(r['last_row']-j+1,r['last_col']-i+1)
            y,x=np.where(rasterize([feat['geometry']],out_shape=shape,transform=t*Affine.translation(i,j)))
            known.append((y+j)*f.width+(x+i))
        pix=p.j.astype('i8')*f.width+p.i
        used=np.isin(pix,np.concatenate(known))
        assert used.sum()==119486
        p=p[~used].sort_values(['label','alt','s'])
        for (name,alt),g in p.groupby(['label','alt']):
            for part,h in g.groupby((g.s.diff()>.75).cumsum()):
                i,j=int(h.i.min()),int(h.j.min())
                z=np.zeros((h.j.max()-j+1,h.i.max()-i+1),bool)
                z[h.j-j,h.i-i]=True
                assert z.sum()==len(h)
                q=f.read(1,window=rio.windows.Window(i,j,z.shape[1],z.shape[0]))
                assert np.all(q[z]==243)
                geom=polygon(z,t*Affine.translation(i,j))
                record=dict(group=name,other=core.ga.labels(alt),part=int(part)+1,pixels=len(h),km2=h.a.sum(),
                       x=h.x.mean(),y=h.y.mean(),s_min=h.s.min(),s_max=h.s.max(),first_row=j,first_col=i,last_row=j+z.shape[0]-1,last_col=i+z.shape[1]-1)
                stats.append(record)
                features.append(dict(type='Feature',geometry=geom,properties=record))
    doc=dict(type='FeatureCollection',name='Remaining 9x9 cores with value 243 (display checks only)',
        source=src['source'],features=features)
    a=pd.DataFrame(stats)
    assert a.pixels.sum()==71390
    a.to_csv(P102/'rest.csv',index=False,float_format='%.12g')
    (P102/'rest.geojson').write_text(json.dumps(doc,separators=(',',':'),ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    print(len(a),a.pixels.sum(),a.km2.sum())
    print(a.groupby(['group','other']).agg(n=('pixels','sum'),km2=('km2','sum')).round(5))
if __name__=='__main__':run()
