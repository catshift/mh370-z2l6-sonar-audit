"""Extract the public v3.6 image coordinate transform from surrounding structure, not the pins."""
from register import *
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
PLATE7=CACHE/'sources'/'route.jpg'
LABELS=dict(light=(650.8,689.0),radar=(990.6,497.0),offset=(965.2,458.3),start=(735.1,335.0),end=(684.3,369.9),
            UAE343=(434.8,243.2),UAE405=(821.9,420.2),UAE435=(1231.9,603.0),IGO053=(1217.2,588.6),
            QTR945=(1511.8,942.0),SIA346=(1522.5,843.0))
def source():
    p=cv2.imread(str(PLATE7))
    m=(np.ptp(p.astype('i'),axis=2)>15).astype('u1')
    m=cv2.dilate(m,np.ones((19,19),'u1'))
    for x,y in LABELS.values():cv2.circle(m,(round(x),round(y)),24,1,-1)
    m[:60,860:]=1
    q=read(ID,(89.,2.,101.5,10.5),LAYERS)
    return q,cv2.cvtColor(p,cv2.COLOR_BGR2GRAY),m==0
def initial(q,p,ok):
    cv2.setRNGSeed(370)
    det=cv2.SIFT_create(nfeatures=5000,contrastThreshold=.014)
    a,aa=det.detectAndCompute(p,ok.astype('u1'))
    v=np.clip(42+240*np.clip(q['rad'],-.3,1.2),0,255).astype('u1')
    i,ii=det.detectAndCompute(v,None)
    matches=cv2.BFMatcher().knnMatch(aa,ii,k=2)
    use=[m for m,b in matches if m.distance<.78*b.distance]
    x=np.array([a[m.queryIdx].pt for m in use])
    y=np.array([i[m.trainIdx].pt for m in use])
    mx,z=cv2.estimateAffine2D(x,y,ransacReprojThreshold=3.,maxIters=50000,confidence=.999,refineIters=25)
    j=z[:,0]>0
    print('features',len(a),len(i),'matches',len(use),j.sum(),'transform',mx)
    print('range',x[j].min(0),x[j].max(0))
    return mx
def angles(q,pixels):
    x,y=pixels.T
    return np.column_stack((q['x'][0]+x*q['trans'].a,q['y'][0]+y*q['trans'].e))
def coarse():
    q,p,m=source()
    print(sha256(PLATE7.read_bytes()).hexdigest(),p.shape,q['rad'].shape)
    mx=initial(q,p,m)
    a=np.array(list(LABELS.values()))
    print(pd.DataFrame(angles(q,a@mx[:,:2].T+mx[:,2]),index=LABELS))
def tiles(q,p,ok,mx):
    # In each patch estimate the signed residual from the first registration.
    # The Earth grid has higher sampling frequency than the screenshot.
    radius=25
    pad=5
    iy,ix=np.mgrid[-radius-pad:radius+pad+1,-radius-pad:radius+pad+1].astype('f')
    rows=[]
    for i,y in enumerate(range(40,p.shape[0]-radius,54)):
        for j,x in enumerate(range(58,p.shape[1]-radius,54)):
            patch=np.s_[y-radius:y+radius+1,x-radius:x+radius+1]
            m=ok[patch].astype('f')
            if m.mean()<.85:continue
            src=p[patch].astype('f')
            if np.std(src[m>0])<1.:continue
            src=(src-np.sum(src*m)/m.sum())*m
            src/=np.linalg.norm(src)
            a,b=(mx[:,:2]@np.array([ix+x,iy+y]).reshape(2,-1)+mx[:,2,None]).reshape(2,*iy.shape).astype('f')
            z=cv2.remap(q['rad'],a,b,cv2.INTER_LINEAR)
            if np.mean(z>-1.)<.99:continue
            z=np.clip(z,-.5,1.25)
            def corr(t,w):return cv2.matchTemplate(t,w,cv2.TM_CCORR)
            r=corr(z,src)/np.maximum(.1,np.sqrt(np.maximum(corr(z*z,m)-corr(z,m)**2/m.sum(),0.)))
            u,v=np.unravel_index(r.argmax(),r.shape)
            if min(u,v)<1 or max(u,v)>=2*pad:continue
            def fine(a,b,c):
                return 0.5*(a-c)/(a-2*b+c) if a-2*b+c<0 else 0.
            dv=fine(*r[u,v-1:v+2])
            du=fine(*r[u-1:u+2,v])
            rows.append(dict(x=x,y=y,corr=r[u,v],dx=v-pad+dv,dy=u-pad+du,
                         bright=np.mean(z>.4),test=int((i+j)%2==0),ok=m.mean()))
    return pd.DataFrame(rows)
def estimate(q,p,m):
    mx=initial(q,p,m)
    t=tiles(q,p,m,mx)
    a=t[(t['corr']>.45)&(t.dx.abs()<2.5)&(t.dy.abs()<2.5)].copy()
    c=np.stack([a.x/1000,a.y/1000,np.ones(len(a))],axis=1)
    y=a[['dx','dy']].to_numpy()
    train=a.test.to_numpy()==0
    def loss(v):return (c[train]@v.reshape(3,2)-y[train]).ravel()
    coef=least_squares(loss,np.zeros(6),loss='soft_l1',f_scale=.11).x.reshape(3,2)
    err=np.linalg.norm(c@coef-y,axis=1)
    a['err_px']=err
    t['err_px']=a.err_px
    store_csv(t,'route_tiles.csv')
    print('training, held-out',train.sum(),(~train).sum(),'held-out residual quantiles (px)',np.quantile(err[~train],[.5,.9,.95,.99]))
    z=mx+mx[:,:2]@(coef.T/np.array([1000.,1000.,1.]))
    print('refined',z)
    return z
def run():
    import peaks as peak
    q,p,m=source()
    print(sha256(PLATE7.read_bytes()).hexdigest())
    mx=estimate(q,p,m)
    xi=np.array(list(LABELS.values()))
    lonlat=angles(q,xi@mx[:,:2].T+mx[:,2])
    out=[]
    for label,(u,v),(x,y) in zip(LABELS,xi,lonlat):
        i=int(np.argmin(abs(q['y']-y)))
        j=int(np.argmin(abs(q['x']-x)))
        a=peak.at(q,i,j,43)
        for radius in [1.5,3.,5.,7.]:
            f=peak.features(a,x,y,km=radius)
            ii=np.argmin(abs(q['y']-f['y']))
            jj=np.argmin(abs(q['x']-f['x']))
            out.append(dict(label=label,pixel_x=u,pixel_y=v,plate_x=x,plate_y=y,radius=radius,
                     cloud=q['cloud'][ii,jj],flag=q['flag'][ii,jj],**f))
    d=pd.DataFrame(out)
    store_csv(d,'route.csv','%.10g')
    print(d[d.radius==3.][['label','plate_x','plate_y','x','y','offset_km','peak','excess','snr','sample','cloud']].round(5).to_string(index=False))
if __name__=='__main__':run()
