"""Site 1, 18 MOT editions. Map history and optical registration independent of coverage classification."""
from archive_reports import *
import cv2
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.optimize import least_squares
from pyproj import Transformer,CRS
cv2.setNumThreads(1)
cv2.setRNGSeed(1047)
PANELS=[28,39,6,7,33,33,33,36,36,36,31,33,31,31,36,31,31,30]
@lru_cache(None)
def pic(n):
    a=pd.read_csv(ROOT/'panels.csv').query('n==@n')
    q=a[a.xref==PANELS[n-1]].iloc[0]
    f=CACHE/f'u{n}_{q.xref}.{q.ext}'
    b=f.read_bytes();assert hashlib.sha256(b).hexdigest()==q.sha
    im=np.asarray(Image.open(io.BytesIO(b)).convert('RGB'))
    assert im.shape==(q.h,q.w,3)
    return im
# Base graticule manually checked. The center is obscured by the Site 1 shape.
REF=np.array([[133,22],[334,24],[537,28],[136,261],[333,261],[532,266],[137,500],[330,500],[524,503]],float)
LL=np.array([[x,y] for y in [-32,-34,-36]for x in [92,94,96]])
def refmask():
    im=np.zeros(pic(10).shape[:2],np.uint8)
    # Fit to common seafloor texture only, well outside all polygons and labels.
    rectangles=[(37,51,239,152),(72,154,200,239),(54,260,147,310),(442,305,539,549),
                (350,430,446,559),(260,506,350,573),(245,53,332,99),(355,272,374,310)]
    for a,b,c,d in rectangles:im[b:d,a:c]=1
    for p in REF:cv2.circle(im,tuple(p.astype(int)),10,0,-1)
    return im
def normal(n):
    z=pic(n).astype(float).mean(axis=2)
    return np.clip(127+(gaussian_filter(z,1.)-gaussian_filter(z,12))*5,0,255).astype('uint8')
def initial(n):
    if n==10:return np.eye(2,3),0,0
    detector=cv2.SIFT_create(contrastThreshold=.018)
    a1,a2=detector.detectAndCompute(normal(10),refmask())
    b1,b2=detector.detectAndCompute(normal(n),None)
    pts=cv2.BFMatcher().knnMatch(a2,b2,k=2)
    pick=[u for u,v in pts if u.distance<.78*v.distance]
    x=np.array([a1[k.queryIdx].pt for k in pick])
    y=np.array([b1[k.trainIdx].pt for k in pick])
    w,sel=cv2.estimateAffine2D(x,y,ransacReprojThreshold=3.,confidence=.999)
    assert w is not None and sel.sum()>6,(n,len(pick))
    return w,len(pick),sel.sum()
def move(p,w):return np.asarray(p)@w[:,:2].T+w[:,2]
def align(n):
    w,nr,m=initial(n)
    if n==10:return w,(nr,m,0.,0.,0.,0.)
    ref=normal(10).astype(float);im=normal(n).astype(float)
    y,x=np.nonzero(refmask()[::3,::3])
    xy=np.column_stack([x*3.,y*3.]);t=ref[y*3,x*3]
    # checkerboard 60 px blocks for independent residuals within background.
    hold=(np.floor(xy[:,0]/60).astype(int)+np.floor(xy[:,1]/60).astype(int))%3==1
    def corr(w,mask):
        a=move(xy[mask],w)
        u=map_coordinates(im,a[:,::-1].T,order=1)
        return np.corrcoef(t[mask],u)[0,1]
    start=corr(w,hold)
    for sig in [2.,.8]:
        yy=gaussian_filter(ref,sig)[y*3,x*3]
        b=gaussian_filter(im,sig)
        def residual(k):
            a=move(xy[~hold],k[:6].reshape(2,3))
            return yy[~hold]-k[6]*map_coordinates(b,a[:,::-1].T,order=1)
        r=least_squares(residual,np.r_[w.ravel(),1.],loss='soft_l1',f_scale=10,x_scale='jac',max_nfev=40)
        w=r.x[:6].reshape(2,3)
    return w,(nr,m,start,corr(w,~hold),corr(w,hold),r.x[-1])
def cross(n,rough,radius=7):
    gray=pic(n).mean(axis=2).astype(np.float32)
    # Narrow arms on a locally varying background. Use both horizontal and vertical components.
    yy,xx=np.mgrid[-6:7,-6:7]
    key=(np.exp(-.5*(xx/.64)**2-.5*(yy/2.7)**4)+np.exp(-.5*(yy/.64)**2-.5*(xx/2.7)**4))
    high=gaussian_filter(gray,1.9)-gray
    template=key-gaussian_filter(key,1.9)
    c=cv2.matchTemplate(high.astype('f'),template.astype('f'),cv2.TM_CCOEFF_NORMED)
    c=np.pad(c,6,constant_values=-1.)
    score=[];pts=[]
    for x,y in np.round(rough).astype(int):
        yy,xx=np.unravel_index(c[max(0,y-radius):y+radius+1,max(0,x-radius):x+radius+1].argmax(),
              c[max(0,y-radius):y+radius+1,max(0,x-radius):x+radius+1].shape)
        u=max(0,x-radius)+xx;v=max(0,y-radius)+yy
        def refine(t):return .5*(t[0]-t[2])/min(t[0]+t[2]-2.*t[1],-1.e-8)
        pts.append([u+np.clip(refine(c[v,u-1:u+2]),-.5,.5),v+np.clip(refine(c[v-1:v+2,u]),-.5,.5)])
        score.append(c[v,u])
    return np.array(pts),np.array(score)
@lru_cache(None)
def proj(cm):
    if cm==0:return None
    crs=CRS.from_proj4(f'+proj=tmerc +lon_0={cm} +lat_0=-34 +k=0.9996 +ellps=WGS84 +units=km')
    return Transformer.from_crs(4326,crs,always_xy=True)
def cart(ll,cm=93):
    if cm==0:return (np.asarray(ll)-[94,-34])*[92,111]
    return np.column_stack(proj(cm).transform(*np.asarray(ll).T))
def fit(x,y,keep):
    return np.linalg.lstsq(np.c_[x[keep],np.ones(sum(keep))],y[keep],rcond=None)[0].T
def basefit(cm=93):
    pts,sc=cross(10,REF,6)
    use=np.arange(len(sc))!=4
    return fit(cart(LL,cm),pts,use)
def main():
    pp=[];rows=[];params=[]
    for cm in [93,94,99,0]:
        pts,sc=cross(10,REF,6);use=np.arange(9)!=4
        z=cart(LL,cm)
        for j in range(9):
            a=fit(z,pts,use);b=fit(z,pts,use&(np.arange(9)!=j))
            dif=pts[j]-move(z[j],a)
            pp.append(dict(cm=cm,j=j,lon=LL[j,0],lat=LL[j,1],u=pts[j,0],v=pts[j,1],score=sc[j],x=dif[0],y=dif[1],
                    err=np.linalg.norm(dif),hold=np.linalg.norm(pts[j]-move(z[j],b)),use=use[j]))
    df=pd.DataFrame(pp);df.to_csv(ROOT/'graticule.csv',index=False,float_format='%.6f')
    print(df.query('cm==93')[['j','u','v','score','err','hold']].round(3).to_string(index=False))
    print(df[df.use].groupby('cm').hold.agg(['mean','max']).round(4))
    z=move(cart(LL),basefit())
    for n in range(1,19):
        w,stats=align(n)
        q=move(z,w);pts,sc=cross(n,q,5)
        tx=np.linalg.norm(q-pts,axis=1)
        ok=(np.arange(len(tx))!=4)&(sc>.60)
        params.append(dict(n=n,panel=PANELS[n-1],**{f'w{i}':v for i,v in enumerate(w.ravel())},
                    tentative=stats[0],inliers=stats[1],raw=stats[2],train=stats[3],test=stats[4],scale=stats[5],
                    checks=ok.sum(),med=np.median(tx[ok]) if ok.any() else np.nan,high=tx[ok].max() if ok.any() else np.nan))
        print(n,'initial',stats[1],np.round(stats[2:5],3),np.round(tx[ok],2),flush=True)
        for j in range(9):
            rows.append(dict(n=n,j=j,lon=LL[j,0],lat=LL[j,1],u=pts[j,0],v=pts[j,1],x=q[j,0],y=q[j,1],
                        score=sc[j],err=tx[j],selected=ok[j]))
    pd.DataFrame(rows).to_csv(ROOT/'ticks.csv',index=False,float_format='%.6f')
    pd.DataFrame(params).to_csv(ROOT/'warps.csv',index=False,float_format='%.9f')
if __name__=='__main__':main()
