"""Generate offline geographic layers. Full mosaic access is only needed to rebuild images.
All image bounds are pixel edges in WGS84. Spherical Mercator for display only.
"""
from pathlib import Path
import numpy as np,pandas as pd,cv2,netCDF4 as nc,json,sys
from contextlib import ExitStack
from PIL import Image
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE/'phase6'))
import dense as d
def my(y):return np.degrees(np.arcsinh(np.tan(np.radians(y))))
def lat(y):return np.degrees(np.arctan(np.sinh(np.radians(y))))
def warp(a,north,south):
    ny,nx=a.shape[:2]
    h=round(ny*(my(north)-my(south))/(north-south))
    yy=lat(my(north)+(np.arange(h)+.5)/h*(my(south)-my(north)))
    rr=(((north-yy)/(north-south))*ny-.5).astype('f')
    return cv2.remap(a,np.tile(np.arange(nx,dtype='f'),(h,1)),np.broadcast_to(rr[:,None],(h,nx)),cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
def overview():
    z,h=d.read(0)
    # Integrate every 50x50 block of public mask samples before display re-projection.
    k=50;X=d.width//k;Y=d.height//k
    assert (X*k,Y*k)==(d.width,d.height)
    j,l,r=z.T
    r=r+1
    b=np.zeros((Y,X+1),dtype='i4')
    ends=b.copy()
    for c,sign in [(l,1),(r,-1)]:
        np.add.at(b,(j//k,c//k),sign*k)
        np.add.at(ends,(j//k,c//k),-sign*(c%k))
    blank=np.cumsum(b[:,:X],axis=1)+ends[:,:X]
    assert blank.min()==0 and blank.max()==k*k and blank.sum()==h[:,0].sum()
    opacity=np.rint((1.-blank/(k*k))*255).astype('u1')
    N=d.TOP; S=N-d.height*d.step; W=d.LEFT; E=W+d.width*d.step
    warped=warp(opacity,N,S)
    img=Image.new('P',(warped.shape[1],warped.shape[0]))
    img=Image.fromarray(warped).convert('P')
    img.putpalette([79,209,181]*256)
    img.save(HERE/'coverage.png',transparency=bytes(range(256)),optimize=True)
    print('coverage',W,S,E,N,warped.shape,int(blank.sum()),flush=True)
    return [W,S,E,N]
def terrain():
    with nc.Dataset(BASE/'phase16'/'.cache'/'floor22.nc') as f:
        xx=np.asarray(f['longitude'][:]);yy=np.asarray(f['latitude'][:])
        u=(xx>81)&(xx<101);v=(yy>-43)&(yy<-29)
        z=np.asarray(f['z'][:])[np.ix_(v,u)].astype('f')
        x,y=xx[u],yy[v]
    if y[0]<y[-1]:y=y[::-1];z=z[::-1]
    dx,dy=np.median(np.diff(x))*.5,-np.median(np.diff(y))*.5
    assert dx>0 and dy>0 and z.min()>-11000
    W,S,E,N=x[0]-dx,y[-1]-dy,x[-1]+dx,y[0]+dy
    z=warp(z,N,S)
    gy,gx=np.gradient(z,1500,1500)
    # Oblique shade from upper left. Palette dark to light.
    f=np.clip((gx+gy)*2.7,-.65,1.15)
    pal=[(-6600,[5,21,34]),(-5300,[11,33,48]),(-4300,[24,54,71]),(-3400,[42,76,88]),(-2200,[78,110,113]),(-400,[113,138,137])]
    u,q=zip(*pal)
    rgb=np.stack([np.interp(z,u,k) for k in zip(*q)],axis=-1)
    img=np.clip(rgb*(1+f[:,:,None]*.64),0,255).astype('u1')
    Image.fromarray(img).save(HERE/'relief.jpg',quality=93,subsampling=0,optimize=True)
    return [W,S,E,N]
def tiles():
    pts=pd.read_csv(BASE/'phase17'/'points.csv')
    rows=pts[pts.origin.isin(['full','belt','union'])]
    assert len(rows)==57
    dest=HERE/'snips';dest.mkdir(exist_ok=True)
    out={}
    with ExitStack() as stack:
        layers={k:stack.enter_context(d.rio.open(d.tif(k))) for k in d.fixedkeys}
        for row in rows.itertuples():
            n=200
            x,y=row.lon,-row.south
            # Approximate 5 m ground sample spacing (east-west WGS84) at the centre.
            step=5./d.scales(y)[0]
            if row.id=='B0001':step*=2.
            q=np.arange(-n,n+1)*step
            xx=x+q;yy=lat(my(y)-q)
            z=np.zeros((2*n+1,2*n+1),'u1')
            names=[]
            for key,r in layers.items():
                data=d.readxy(r,xx,yy)
                echo,ok=d.strength(data,key)
                if not ok.any():continue
                mask=ok&(z==0)
                if mask.sum()==0:continue
                names.append(key)
                a,b=np.percentile(echo[ok],[1,99])
                z[mask]=np.clip((echo[mask]-a)*204./max(1.,b-a)+29.,24.,240.).astype('u1')
            assert z[n,n]==0 and z.max()>0
            pic=Image.fromarray(z).convert('P')
            pal=np.stack([np.arange(256)]*3,axis=-1)
            pal[0]=[8,26,38]
            pic.putpalette(pal.ravel().tolist())
            pic.save(dest/(row.id+'.png'),optimize=True)
            r=step*(n+.5)
            out[row.id]=dict(box=[x-r,lat(my(y)-r),x+r,lat(my(y)+r)],names=names,m=round(step*d.scales(y)[0]*len(q)))
    print('tiles',len(out),flush=True)
    return out
if __name__=='__main__':
    D=dict(tiles=tiles(),ocean=terrain(),cover=overview())
    (HERE/'bounds.json').write_text(json.dumps(D,indent=1)+'\n',encoding='utf8')
