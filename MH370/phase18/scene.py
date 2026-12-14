"""Measure single-pass World Bank DNB/IR/quality/sample maps. No on-the-fly interpolation."""
import sys
from pathlib import Path
from functools import lru_cache
from hashlib import file_digest
import numpy as np
import pandas as pd
import cv2
import rasterio
from rasterio.features import rasterize
from rasterio.windows import Window
from affine import Affine
from shapely.geometry import Polygon
from pyproj import Geod
from scipy.spatial import cKDTree
from archive import HOME,CACHE,WB

sys.path.insert(0,str(HOME.parent/'phase5'))
import coasts

X,Y=94.1292,5.3686
AIR=(94.2124,5.3539)
ID='npp_d20140307_t1854027_e1859431_b12221'
G=Geod(ellps='WGS84')
SUF=dict(rad='rade9',flag='vflag',sample='samples',ir='rad',moon='li')
def store_csv(d,name,fmt='%.8f'):
    kw=dict(compression=dict(method='gzip',mtime=0)) if name.endswith('.gz') else {}
    d.to_csv(HOME/name,index=False,float_format=fmt,**kw)
def xyz(x,y):
    x,y=np.deg2rad(x),np.deg2rad(y)
    return np.stack((np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)),axis=-1)
def geod(x,y,u,v):
    return G.inv(*np.broadcast_arrays(x,y,u,v))[2]*.001
def areas(y,dx,dy):
    # ellipsoid; midpoint quadrature across one cell in latitude
    e2=G.es
    return (G.a/1000)**2*(1-e2)*np.cos(np.deg2rad(y))/((1-e2*np.sin(np.deg2rad(y))**2)**2)*abs(np.deg2rad(dx)*np.deg2rad(dy))
def files(name=ID,layers=tuple(SUF)):
    src=CACHE/name[5:11]
    return {k:next(src.glob(f'*{name}*.{SUF[k]}.co.tif')) for k in layers}
def manifest(name=ID,layers=tuple(SUF)):
    rows=[]
    for k,p in files(name,layers).items():
        with p.open('rb') as f: digest=file_digest(f,'sha256').hexdigest()
        with rasterio.open(p) as ds:
            rows.append(dict(layer=k,url=WB+p.relative_to(CACHE).as_posix(),size=p.stat().st_size,
                sha256=digest,width=ds.width,height=ds.height,epsg=ds.crs.to_epsg(),dtype=ds.dtypes[0]))
    return pd.DataFrame(rows)

def read(name=ID, box=None, layers=tuple(SUF)):
    d={}
    paths=files(name,layers)
    for k in layers:
        with rasterio.open(paths[k]) as ds:
            if box is None: win=Window(0,0,ds.width,ds.height)
            else:
                x0,y0,x1,y1=box
                i0,j0=ds.index(x0,y1);i1,j1=ds.index(x1,y0)
                win=Window(j0,i0,j1-j0+1,i1-i0+1).intersection(Window(0,0,ds.width,ds.height))
            trans=ds.window_transform(win)
            if d: assert trans==d['trans'] and ds.crs.to_epsg()==4326
            d[k]=ds.read(1,window=win)
            d['trans']=trans
    d['x']=trans.c+(np.arange(win.width)+.5)*trans.a
    d['y']=trans.f+(np.arange(win.height)+.5)*trans.e
    d['off']=(win.row_off,win.col_off)
    if 'flag' in d:
        f=d['flag']
        d['cloud']=((f>>3)&3).astype('u1')
        d['valid']=((f>>31)==0)&(d['sample']>0)&(d['sample']<=4064)&(d['rad']>-1.5)&np.isfinite(d['rad'])
        d['good']=d['valid']&((f&(4|(3<<14)|(3<<22)|(1<<24)))==0)&(((f>>6)&3)==2)&(d['cloud']==0)
    return d

@lru_cache(maxsize=3)
def distance_grid(w=78,s=-15,e=117,n=16,k=240):
    """Conservative land mask and approximate nearest-shore distances (km), 0.00417° default."""
    key=CACHE/f'land_{w}_{s}_{e}_{n}_{k}.npy'
    if key.exists(): return np.load(key,mmap_mode='r')
    coasts.W,coasts.S,coasts.E,coasts.N=w,s,e,n
    land=rasterize(((Polygon(a),1) for _,a in coasts.read()),out_shape=((n-s)*k,(e-w)*k),
                   transform=Affine(1/k,0,w,0,-1/k,n),all_touched=True,dtype='uint8')
    # use the smallest zonal metric in the box (a conservative erosion)
    dist=cv2.distanceTransform(1-land,cv2.DIST_L2,cv2.DIST_MASK_PRECISE)
    dist*=min(110.56,111.31*np.cos(np.deg2rad(max(abs(s),abs(n)))))/k
    dist=np.maximum(dist-1.415*111.33/k,0.)
    np.save(key,dist)
    return dist
def shore(x,y,k=240):
    d=distance_grid(k=k)
    iy=((16-y)*k).astype(int)
    ix=((x-78)*k).astype(int)
    assert min(ix.min(),iy.min())>=0 and iy.max()<d.shape[0] and ix.max()<d.shape[1]
    return d[iy,ix]
def target(d,x=X,y=Y,km=1.5):
    i=int(np.argmin(abs(d['y']-y)));j=int(np.argmin(abs(d['x']-x)))
    a,b=np.mgrid[i-6:i+7,j-6:j+7]
    dist=geod(x,y,d['x'][b],d['y'][a])
    r=d['rad'][a,b]
    loc=(dist<=km)&d['valid'][a,b]
    v=np.max(r[loc])
    ok=loc&(r==v)
    t=np.argmin(np.where(ok,dist,np.inf))
    return int(a.flat[t]),int(b.flat[t]),v
def cutout(d):
    i,j,v=target(d)
    a,b=np.mgrid[i-14:i+15,j-14:j+15].reshape(2,-1)
    q=pd.DataFrame(dict(row=a+d['off'][0],col=b+d['off'][1],lon=d['x'][b],lat=d['y'][a],
           km=geod(X,Y,d['x'][b],d['y'][a]),**{k:d[k][a,b] for k in (*SUF,'cloud','valid','good')}))
    store_csv(q,'cutout.csv.gz','%.10g')
    print(q.query('km<2').sort_values('rad',ascending=False).head(9).to_string(index=False))
    print('shore',shore(d['x'][j],d['y'][i]))
    return q
if __name__=='__main__':
    store_csv(manifest(),'sources.csv')
    cutout(read(box=(93,4,95,7)))
