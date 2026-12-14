"""Use the original, continuous 150 m Web Mercator GA grid instead of unarchived, resliced inputs."""
from component import *
import rasterio
import shapely as sh
from pyproj import Transformer
from hashlib import sha256
from scipy.ndimage import sobel
def raster(out=True):
    grid=m.X.shape
    siz=m.X.size
    # 0.25 deg slope classes through 60 degrees. Valid neighbor counts are less than 255 per grid cell.
    hist=np.zeros((siz,240),'u1')
    az=np.zeros(siz);zt=az.copy();rough=az.copy()
    src=next((HERE.parent/'phase2').glob('*150m*tif'))
    print(src.name,sha256(src.read_bytes()).hexdigest(),flush=True)
    with rasterio.open(src) as ds:
        assert ds.crs.to_epsg()==3857 and ds.res==(150.,150.)
        tr=Transformer.from_crs(ds.crs,4326,always_xy=True)
        both=Transformer.from_crs(4326,ds.crs,always_xy=True)
        top,left=ds.index(*both.transform(85.5,-32))
        bottom,right=ds.index(*both.transform(97.5,-39))
        # Pixel centers. One native-pixel halo on all sides avoids strip-boundary zero-slope artifacts.
        cols=np.arange(left,right+1)
        xx,yy=tr.transform(ds.transform.c+ds.transform.a*(cols+.5),np.zeros(len(cols)))
        ix=np.floor((xx-85.5)/.01).astype(int)
        for start in range(top,bottom+1,400):
            stop=min(start+400,bottom+1)
            rr=np.arange(start,stop)
            _,lat=tr.transform(np.zeros(len(rr)),ds.transform.f+ds.transform.e*(rr+.5))
            iy=np.floor((-32-lat)/.01).astype(int)
            v=ds.read(1,window=rasterio.windows.Window(left-1,start-1,len(ix)+2,len(rr)+2)).astype(float)
            v[(v>=0)|(v< -11000)]=np.nan
            c=v[1:-1,1:-1]
            mask=(iy[:,None]>=0)&(iy[:,None]<grid[0])&(ix[None,:]>=0)&(ix[None,:]<grid[1])
            ii=iy[:,None]*grid[1]+ix[None,:]
            occ=mask&np.isfinite(c)
            az+=np.bincount(ii[occ],minlength=siz)
            zt+=np.bincount(ii[occ],weights=c[occ],minlength=siz)
            # Physical spacing for EPSG:3857 projected metres at each latitude on WGS84.
            phi=np.radians(lat[:,None])
            s=1-m.WGS.es*np.sin(phi)**2
            dx=150*np.cos(phi)/np.sqrt(s);dy=dx*(1-m.WGS.es)/s
            diffx=sobel(v,axis=1)[1:-1,1:-1]/(8*dx)
            diffy=sobel(v,axis=0)[1:-1,1:-1]/(8*dy)
            tri=np.zeros_like(c)
            for i in range(3):
                for j in range(3):
                    if i!=1 or j!=1:tri+=(v[i:i+len(rr),j:j+len(ix)]-c)**2
            tri=np.sqrt(tri/8.)
            ok=mask&np.isfinite(tri)
            inds=ii[ok]
            rough+=np.bincount(inds,weights=tri[ok],minlength=siz)
            outbin=np.minimum(239,np.floor(np.degrees(np.arctan(np.hypot(diffx[ok],diffy[ok])))*4)).astype(int)
            np.add.at(hist,(inds,outbin),1)
    n=hist.sum(axis=1)
    assert n.max()<255 and az.max()<255
    p90=np.full(siz,np.nan)
    for i in range(0,siz,20000):
        idx=slice(i,i+20000)
        cdf=np.cumsum(hist[idx],axis=1,dtype=np.int16)
        q=np.argmax(cdf>=np.ceil(.90*n[idx,None]),axis=1)
        p90[idx]=np.where(n[idx],.25*(q+.5),np.nan)
    data=dict(slope=p90.reshape(grid),tri=(rough/np.where(n,n,np.nan)).reshape(grid),
             depth=(zt/np.where(az,az,np.nan)).reshape(grid),n=n.reshape(grid).astype('u1'))
    d=common()
    for r in (25,40):
        a=abs(d['arc'])<=1.852*r
        print(r,'valid cells',np.mean(n.reshape(grid)[a]>0),'area',m.sumkm(a&(n.reshape(grid)>0))/m.sumkm(a))
    # Independently inspect coverage attributed to the WFS subset. Never assume it represents illumination quality.
    filename=CACHE/'phase2_sss_deeptow.geojson'
    js=json.loads(filename.read_bytes())
    assert len(js['features'])==1
    g=sh.geometry.shape(js['features'][0]['geometry'])
    data['tow']=m.burn(g)
    if out:np.savez_compressed(CACHE/'terrain.npz',**data)
    return data
if __name__=='__main__':raster()
