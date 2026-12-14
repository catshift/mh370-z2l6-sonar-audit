"""Common regional sample lattice and independent depth-derived slope."""
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd
import pyproj,rasterio as rio
from scipy.ndimage import map_coordinates as sample,uniform_filter
from contextlib import ExitStack
import sys,time
HERE=Path(__file__).resolve().parent
CACHE=HERE/'.cache'
sys.path[:0]=[str(HERE.parent/'phase6'),str(HERE.parent)]
import study as data
XC,YC=88.3,-38.
E,N=data.scales(YC)
MERC=pyproj.Transformer.from_crs(4326,3857,always_xy=True)
DEPTH=next((HERE.parent/'phase2').glob('Southern*.tif'))
WIDTH=100_000
def lattice(step=100,W=WIDTH):
    k=np.arange(-W+step/2,W,step)
    return XC+k/E,YC-k/N
def coordinates(x,y):return (x-XC)*E,(y-YC)*N
def correction(y):
    e,n=data.scales(y)
    return e*n/(E*N)
def relative(x,y):
    r=np.radians(y)
    v=1.-.0066943799901413165*np.sin(r)**2
    return np.cos(r)/np.sqrt(v),.9933056200098587*np.cos(r)/v**1.5
def region(f,x,y,pad):
    a,_=MERC.transform(x,np.full_like(x,YC))
    _,b=MERC.transform(np.full_like(y,XC),y)
    i=(a-f.transform.c)/f.transform.a-.5
    j=(b-f.transform.f)/f.transform.e-.5
    l=int(np.floor(i.min()))-pad;t=int(np.floor(j.min()))-pad
    h=int(np.ceil(j.max()))-t+pad+1;w=int(np.ceil(i.max()))-l+pad+1
    assert l>=0 and t>=0 and t+h<=f.height and l+w<=f.width
    z=f.read(1,window=rio.windows.Window(l,t,w,h),masked=True).astype('float32').filled(np.nan)
    z[(z<-20000)|(z>10000)]=np.nan
    return z,i-l,j-t
def aggregate(q,rows,cols,order=0):
    return sample(q,np.array(np.broadcast_arrays(rows[:,None],cols[None,:])),order=order,mode='nearest')
def calc():
    x,y=lattice()
    xfac,yfac=relative(x,y)
    with rio.open(DEPTH) as f:
        z,ix,iy=region(f,x,y,40)
        assert f.res[0]==150
        out=dict(x=x,y=y)
        raw=aggregate(z,iy,ix)
        out['depth']=-raw
        for name,factor in [('native',1),('smooth',14)]:
            if factor>1:
                # Area means over a neighbourhood approximately one angular minute.
                nz=np.where(np.isfinite(z),z,0)
                den=uniform_filter(np.isfinite(z).astype('f'),size=(16,12))
                q=np.divide(uniform_filter(nz,size=(16,12)),den,out=np.full_like(z,np.nan),where=den>=.90)
                sx,sy=12,16
            else:q=z;sx=sy=1
            ew=(aggregate(q,iy,ix+sx)-aggregate(q,iy,ix-sx))/(2*150*sx*xfac[:,None])
            ns=(aggregate(q,iy-sy,ix)-aggregate(q,iy+sy,ix))/(2*150*sy*yfac[:,None])
            out['slope_'+name]=np.rad2deg(np.arctan(np.hypot(ew,ns))).astype('float32')
            if name=='native':
                out['east']=ew.astype('float32');out['north']=ns.astype('float32')
        print('depth & slopes',np.isfinite(raw).mean(),np.nanpercentile(out['slope_native'],[25,50,80,90,99,100]))
    with rio.open(data.CACHE/'phase1'/'mbes.tif') as f:
        # Median over 4x4 resolution elements, batching for memory.
        strips=[]
        import warnings
        for j in range(0,len(y),100):
            v,i,r=region(f,x,y[j:j+100],4)
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore',category=RuntimeWarning)
                strips.append(np.nanmedian(np.stack([aggregate(v,r+h,i+k) for h in (-1.5,-.5,.5,1.5) for k in (-1.5,-.5,.5,1.5)]),axis=0))
        out['mb']=np.vstack(strips)
        print('MBES',np.isfinite(out['mb']).mean(),np.nanpercentile(out['mb'],[10,50,90]))
    np.savez_compressed(CACHE/'terrain.npz',**out)
    return out
@lru_cache()
def terrain():
    p=CACHE/'terrain.npz'
    if p.exists():return dict(np.load(p))
    return calc()
def load_sites():
    yield 'T1',88.14,-38.18
    yield 'T2',88.40,-37.73
    yield 'T3',88.49,-37.83
    yield 'T4',88.04,-38.08
    q=pd.read_csv(HERE.parent/'phase32'/'crosswalk.csv')
    d=q[q.public43&q.lon.between(87.75,88.95)&q.lat.between(-38.5,-37.5)].sort_values('lat',ascending=False)
    assert len(d)==9
    for j,r in enumerate(d.itertuples(),1):yield 'C'+str(j),r.lon,r.lat
if __name__=='__main__':calc()
