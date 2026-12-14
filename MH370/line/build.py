"""Build a local no-network viewer of published image cells. The chart traces are estimates."""
from pathlib import Path
import sys,io,base64,hashlib,json
from PIL import Image
P_LINE=Path(__file__).resolve().parent
sys.path.insert(0,str(P_LINE.parent/'phase79'))
from strip79 import *
from rasterio.features import rasterize
from affine import Affine
def rings(g):
    return g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
def build():
    f82=ROOT/'phase82';f85=ROOT/'phase85'
    idx=pd.read_csv(f82/'index.csv')
    meta=pd.read_csv(f85/'lookup.csv').set_index('block')
    anchors=pd.read_csv(f85/'plan.csv')
    distances=pd.read_csv(f85/'distances.csv')
    shapes={u['properties']['id']:u['geometry'] for u in json.loads((f82/'panels.geojson').read_text(encoding='utf8'))['features']}
    inner={u['properties']['id']:u for u in json.loads((ROOT/'phase100'/'within600.geojson').read_text(encoding='utf8'))['features']}
    data=[]
    with ga.ExitStack() as stack:
        fs=ga.opens(stack);f=fs['Go'];a=f.transform
        for block,b in idx.groupby('block'):
            m=meta.loc[block]
            h=max(500,int(b.last_row.max()-b.first_row.min())+130)
            w=int(round(h*1.32))
            top=(int(b.last_row.max()+b.first_row.min())-h)//2
            left=(int(b.last_col.max()+b.first_col.min())-w)//2
            grid=f.read(1,window=rio.windows.Window(left,top,w,h))
            assert grid.shape==(h,w) and grid.min()>=0 and grid.max()<=255
            v=grid.astype('u1')
            transform=a*Affine.translation(left,top)
            def xy(x,y):return [(x-transform.c)/a.a,(y-transform.f)/a.e]
            features=[]
            for row in b.sort_values(['pair','side']).itertuples():
                geometry=shapes[row.id]
                mask=rasterize([geometry],out_shape=v.shape,transform=transform)
                assert mask.sum()==row.pixels and (v[mask>0]==243).all()
                def paths(geom):
                    ids=[]
                    for part in rings(geom):
                        r=[]
                        for ring in part:
                            q=np.asarray(xy(*np.asarray(ring).T)).T
                            assert abs(q-np.round(q)).max()<1.e-5
                            r.append(np.rint(q).astype(int).tolist())
                        ids.append(r)
                    return ids
                ids=paths(geometry)
                unit=None
                if row.id in inner:
                    sub=inner[row.id];prop=sub['properties']
                    clip=rasterize([sub['geometry']],out_shape=v.shape,transform=transform)
                    assert clip.sum()==prop['pixels'] and np.all(clip<=mask)
                    k=xy(prop['x'],prop['y'])
                    assert clip[int(k[1]),int(k[0])]
                    unit=dict(xy=k,x=prop['x'],y=prop['y'],r=prop['radius_m'],area=prop['km2'],
                              n=prop['pixels'],paths=paths(sub['geometry']))
                z=distances[(distances.a==row.id)|(distances.b==row.id)].iloc[0]
                mark=xy(row.x,row.y)
                assert mask[int(mark[1]),int(mark[0])]
                features.append(dict(id=row.id,pair=row.pair,side=row.side,xy=mark,x=row.x,y=row.y,r=row.radius_m,
                     row=[row.first_row,row.last_row],col=[row.first_col,row.last_col],area=row.km2,n=row.pixels,
                     strict=row.strict_km2,offset=round(z.L6_m if m.ne_map else z.linear_m,1),paths=ids,unit=unit))
            u=np.linspace(m.s-7,m.s+7,281)
            q=np.interp(u,anchors.s,anchors.c)
            line=np.round(np.array(xy(*inv(*plane(u,q)))).T,3).tolist()
            limits=[np.round(np.array(xy(*inv(*plane(u,4.919210+.003938*u+off)))).T,3).tolist() for off in [-.6,.6]]
            mx,my=ga.scales(m.y)
            buf=io.BytesIO()
            Image.fromarray(v).save(buf,format='PNG',compress_level=9)
            assert np.array_equal(v,np.array(Image.open(io.BytesIO(buf.getvalue()))))
            data.append(dict(block=int(block),x=m.x,y=m.y,km=m.fromN,direct=bool(m.ne_map),area=m.km2,
                left=left,top=top,dx=a.a,dy=a.e,x0=transform.c,y0=transform.f,w=w,h=h,mpp=mx*a.a,
                line=line,limits=limits,features=features,sha256=hashlib.sha256(v.tobytes()).hexdigest(),
                png=base64.b64encode(buf.getvalue()).decode('ascii')))
            print(block,h,w,len(features),len(buf.getvalue()),hashlib.sha256(v.tobytes()).hexdigest()[:12])
    assert sum(t['n'] for g in data for t in g['features'])==119486
    assert sum(t['unit']['n'] for g in data for t in g['features'] if t['unit'])==57446
    (P_LINE/'data.js').write_text('const lineData='+json.dumps(data,separators=(',',':'))+';\n',encoding='utf8')
if __name__=='__main__':build()
