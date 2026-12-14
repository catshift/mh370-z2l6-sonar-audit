"""Register thumbnails of the 2015 operational overview to surrounding sonar returns only."""
from pathlib import Path
import sys
P86=Path(__file__).resolve().parent;ROOT=P86.parent
C86=P86/'.cache';C86.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT/'phase85'))
from register85 import *
import rasterio as rio
from strip79 import ga
from scipy.ndimage import map_coordinates,gaussian_filter,binary_dilation,distance_transform_edt
from scipy.optimize import minimize
from functools import lru_cache
from pyproj import Transformer
UTM=Transformer.from_crs(4326,32746,always_xy=True).transform
ll=Transformer.from_crs(32746,4326,always_xy=True).transform
def point(page):
    z=pd.read_csv(ROOT/'phase85'/'headers.csv').set_index('page').loc[page-1]
    return np.array(UTM(z.x,z.y))
def xyp(page,col,row,params):
    scale,x0,y0,angle=params
    alpha=angle*np.pi/180.
    x,y=point(page)
    return (x+scale*((col-x0)*np.cos(alpha)+(row-y0)*np.sin(alpha)),
            y+scale*((col-x0)*np.sin(alpha)-(row-y0)*np.cos(alpha)))
def uvp(page,e,n,params):
    scale,x0,y0,angle=params
    alpha=angle*np.pi/180.
    x,y=point(page)
    return (x0+((e-x)*np.cos(alpha)+(n-y)*np.sin(alpha))/scale,
            y0+((e-x)*np.sin(alpha)-(n-y)*np.cos(alpha))/scale)
def prep(page):
    p=C86/f'im{page}.npz'
    if p.exists():return dict(np.load(p))
    dx=25. if page in (72,74,81,89) else 10.
    # Map into a local north-up image of equal grid spacing. Do not interpolate through no-data edges.
    s0,c0=(41.,9.) if page==74 else (-12.,10.)
    x,y=point(page)
    with rio.open(ga.tif('Go')) as src:
        a=src.transform
        cols=np.arange(-1500,1501)
        rows=np.arange(-1200,1201)
        z=np.zeros((len(rows),len(cols)),'f')
        mask=np.zeros_like(z,'u1')
        for i in range(0,len(rows),100):
            cut=slice(i,i+100)
            e,n=np.broadcast_arrays(x+dx*cols[None,:],y-dx*rows[cut,None])
            lon,lat=ll(e,n)
            ii=(lon-a.c)/a.a-.5;jj=(lat-a.f)/a.e-.5
            l,t=int(ii.min())-30,int(jj.min())-30
            w,h=int(ii.max())-l+30,int(jj.max())-t+30
            raw=ga.readij(src,np.arange(l,l+w),np.arange(t,t+h))
            nz=(raw>0)&(raw<256)&(raw!=243)
            # The separate c-band exclusion below also removes all flanks around candidate panels.
            sig=.45*dx/5
            m=cv2.GaussianBlur(nz.astype('f'),(0,0),sig)
            img=cv2.GaussianBlur((raw*nz).astype('f'),(0,0),sig)/np.maximum(.0001,m)
            z[cut]=cv2.remap(img,(ii-l).astype('f'),(jj-t).astype('f'),cv2.INTER_LINEAR)
            mask[cut]=(cv2.remap(m,(ii-l).astype('f'),(jj-t).astype('f'),cv2.INTER_LINEAR)>.98)
    sy,sx=np.mgrid[0:len(rows):12,0:len(cols):12]
    u,v=ll(x+dx*(sx-1500),y-dx*(sy-1200))
    _,offset=sc(u,v)
    w=np.mgrid[0:len(rows),0:len(cols)].astype('f')/12
    c=map_coordinates(offset,w,order=1,mode='nearest').astype('f')
    ret=dict(z=z,dx=dx,mask=mask,c=c)
    np.savez_compressed(p,**ret)
    return ret
@lru_cache()
def fields(page):
    d=prep(page);z=d['z']
    # Typical historical photo resampling. Hold out the complete strip 3.2-6.7 km.
    sm=cv2.GaussianBlur(z,(0,0),3.3)
    mask=(d['mask']>0)&(abs(d['c']-(6.7 if page in (72,81,89) else 4.95))>1.75)
    source=pic(page)
    grey=source.mean(axis=2)
    good=(np.ptp(source,axis=2)<39)&(grey>15)&~binary_dilation(grey>176,iterations=1)
    good[:3]=False;good[-3:]=False;good[:,:3]=False;good[:,-3:]=False
    i,j=np.where(good)
    fold=((j//19+i//17)%2)
    return float(d['dx']),sm,mask,i,j,grey[i,j],fold
def objective(page,fold=-1):
    dx,sm,mask,i,j,v,part=fields(page)
    ok=(part==fold)|(fold<0)
    i,j,v=i[ok].astype('f'),j[ok].astype('f'),v[ok].astype('f')
    def f(p,ret=False):
        scale,x0,y0,angle=p
        a=np.deg2rad(angle)
        x=1500.+scale/dx*((j-x0)*np.cos(a)+(i-y0)*np.sin(a))
        y=1200.+scale/dx*((i-y0)*np.cos(a)-(j-x0)*np.sin(a))
        g=mask[np.rint(y).astype(int).clip(0,len(mask)-1),np.rint(x).astype(int).clip(0,mask.shape[1]-1)]
        g&=(x>0)&(y>0)&(x<sm.shape[1]-1)&(y<len(sm)-1)
        values=map_coordinates(sm,[y[g],x[g]],order=1,mode='nearest')
        u=values.astype('d');w=v[g].astype('d')
        u-=u.mean();w-=w.mean()
        c=np.sum(u*w)/np.sqrt(np.sum(u*u)*np.sum(w*w))
        if ret:return c,len(w)
        return -c
    return f
def one(page,bounds_scale=None):
    f=objective(page)
    low,high=bounds_scale or ((135,255) if page==74 else (48,116))
    scores=[dict(page=page,scale=s,value=-f([s,143.5,107.5,0.])) for s in np.arange(low,high,.5)]
    z=pd.DataFrame(scores);peak=z.scale.iloc[z.value.argmax()]
    rows=[]
    for k in [-1,0,1]:
        obj=objective(page,k);test=objective(page,1-k) if k!=-1 else f
        z['part'+str(k)]=[-obj([s,143.5,107.5,0.]) for s in z.scale]
        peak=z.scale.iloc[z['part'+str(k)].argmax()]
        for rotate in [False,True]:
            x0=np.array([peak,143.5,107.5,0.])
            if rotate:
                x0[:3]=[p.x[0],p.x[1],p.x[2]]
            bounds=[(.96*peak,1.04*peak),(141.5,145.5),(105.5,109.5),(-1.,1.) if rotate else (0.,0.)]
            p=minimize(obj,x0,method='Powell',bounds=bounds,options={'xtol':.001,'ftol':1.e-6,'maxiter':25})
            q=p.x if p.fun<=obj(x0) else x0
            r,n=test(q,True)
            rows.append(dict(page=page,fold=k,rotate=rotate,scale=q[0],u=q[1],v=q[2],angle=q[3],training=-obj(q),held=r,n=n,unshifted=-test([peak,143.5,107.5,0.])))
    a=pd.DataFrame(rows)
    print(a.round(4).to_string(index=False),flush=True)
    return z,a
def run():
    c,v=zip(*(one(i) for i in [74,83]))
    pd.concat(c).to_csv(P86/'scale.csv',index=False,float_format='%.8f')
    pd.concat(v).to_csv(P86/'fit.csv',index=False,float_format='%.8f')
if __name__=='__main__':run()
