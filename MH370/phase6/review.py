"""Recover approximate geotags for the GA 2022 figures from the map border ticks.
Array coordinates are pixel indices, x to right, y down. Independent controls are not used for fitting.
"""
from study import *
import hashlib
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates,gaussian_filter
REPORT='https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf'
MIRROR='https://dl.dropboxusercontent.com/s/iy5yx89wi349lgk/mh370-data-review-2022.pdf?dl=1'
DIGEST='491f60c42cc304790f3beb4f82653376aa9292bce5fed1e094b8ce814496bbf2'
def pdf():
    import pymupdf,requests
    doc=HOME.parent/'tmp'/'pdfs'/'ga-review.pdf';doc.parent.mkdir(exist_ok=True,parents=True)
    if not doc.exists():
        r=requests.get(MIRROR,timeout=120)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==DIGEST
        doc.write_bytes(r.content)
    assert hashlib.sha256(doc.read_bytes()).hexdigest()==DIGEST
    with pymupdf.open(doc) as f:
        assert len(f)==11 and '72.79' in f[7].get_text()
        for i,k in enumerate((12,17,24),1):
            z=f.extract_image(k)
            (CACHE/f'map{i}.jpeg').write_bytes(z['image'])
def edge(figure):
    # Horizontal / vertical graticule intersections at the map frame.
    if figure==3:
        ux=np.array([121,223,325,427,529.5,632,734,836,939,1041,1143.5,1246,1349])
        uy=np.full(13,914.)
        vx=np.full(8,90.5);vy=np.arange(36,891,122)
        lon=94.5+.1*np.arange(13);lat=-32.9-.1*np.arange(8)
        return ux,uy,lon,vx,vy,lat,(977,441),91.4
    ux=np.array([311,694,1078,247,623,999])
    uy=np.repeat([32.5,951.],3)
    vx=np.repeat([63.5,1353.],3);vy=np.array([108,468,829,207,570,933])
    lon=np.tile([94+1/6,95,95+5/6],2)
    lat=-np.tile([32+2/3,33+1/3,34],2)
    return ux,uy,lon,vx,vy,lat,(800,437),210.
def fit(figure,projection=32745,log=False):
    to_geo=pyproj.Transformer.from_crs(projection,4326,always_xy=True)
    to_map=pyproj.Transformer.from_crs(4326,projection,always_xy=True)
    ux,uy,lon,vx,vy,lat,(u,v),mp=edge(figure)
    a,b=to_map.transform(95.3,-33.177)
    def func(p,x,y):
        dx,dy,m,n=p
        return to_geo.transform(a+dx+(np.asarray(x)-u)*m,b+dy-(np.asarray(y)-v)*n)
    def residual(p):
        x=func(p,ux,uy)[0];y=func(p,vx,vy)[1]
        return np.r_[(x-lon)*93200,(y-lat)*111000]
    result=least_squares(residual,[0,0,mp,mp],diff_step=1.e-5)
    p=result.x
    def xy(u,v):return func(p,u,v)
    def uv(x,y):
        i,j=to_map.transform(x,y)
        return u+(i-a-p[0])/p[2],v-(j-b-p[1])/p[3]
    r=residual(p)
    record=dict(fig=figure,epsg=projection,mx=p[2],my=p[3],red_x=xy(u,v)[0],red_y=xy(u,v)[1],
                tick_RMS_m=np.mean(r*r)**.5,tick_max_m=np.max(np.abs(r)),red_offset_m=np.hypot(*p[:2]))
    if log:print(record,'ticks',np.round(r,2),'GP-038_ROV',uv(94.802217,-33.692871))
    return record,xy,uv
def bathy(x,y):
    p=pyproj.Transformer.from_crs(4326,3857,always_xy=True)
    a,b=p.transform(x,y)
    with rio.open(next((HOME.parent/'phase2').glob('Southern*.tif'))) as src:
        assert src.crs.to_epsg()==3857
        (i,j)=~src.transform*(a,b)
        i=i-.5;j=j-.5
        top,left=int(j.min()-2),int(i.min()-2)
        z=src.read(1,window=Window(left,top,int(i.max()-left+3),int(j.max()-top+3)),masked=True).astype('f').filled(np.nan)
        z[(z<-10000)|(z>0)]=np.nan
        return map_coordinates(z,[j-top,i-left],order=1,mode='constant',cval=np.nan)
def test_terrain():
    # Match the hillshade orientations outside the principal legend. Each block searched independently.
    image=cv2.imread(str(CACHE/'map3.jpeg'),cv2.IMREAD_GRAYSCALE).astype('f')
    h,w=image.shape
    meta,xy,_=fit(3)
    yy,xx=np.indices(image.shape)
    z=bathy(*xy(xx,yy))
    good=np.isfinite(z)&(image<244)&(xx>99)&(yy>20)&(xx<1350)&(yy<900)
    good&=~(((xx<264)&(yy>740))|((xx>998)&(yy>513)))
    z[~np.isfinite(z)]=-3800.
    grad_y,grad_x=np.gradient(gaussian_filter(z,1.))
    # Train directional hillshade on every other 100 px checkerboard block, test the others.
    M=np.stack((grad_x,grad_y,grad_x**2+grad_y**2,z-gaussian_filter(z,7)),axis=2)
    M=np.clip(M,[-50,-50,-1500,-200],[50,50,1500,200])
    y0=np.clip(image-gaussian_filter(image,7),-50,50)
    train=good&((xx//100+yy//100)%2==1)
    beta=np.linalg.lstsq(M[train],y0[train],rcond=None)[0]
    est=M@beta
    test=good&~train
    out=[]
    for y in range(100,900,100):
        for x in range(100,1300,100):
            if (y//100+x//100)%2!=0:continue
            sy,sx=np.s_[y:y+100,x:x+100]
            m=test[sy,sx]
            if m.mean()<.80:continue
            v=y0[sy,sx][m]
            def corr(i,j):
                return np.corrcoef(v,est[sy.start+j:sy.stop+j,sx.start+i:sx.stop+i][m])[0,1]
            corrmap=np.array([[corr(i,j) for i in range(-5,6)] for j in range(-5,6)])
            j,i=np.unravel_index(corrmap.argmax(),corrmap.shape)
            out.append(dict(u=x+50,v=y+50,dx=i-5,dy=j-5,valid=m.mean(),r=corrmap[5,5],
                            r_best=corrmap[j,i],r_edge=np.median(corrmap[[0,-1]])))
    s=pd.DataFrame(out);s.to_csv(HOME/'map_registration.csv',index=False,float_format='%.5f')
    print('hillshade',beta,s.describe().round(3).to_string())
    return s
if __name__=='__main__':
    pdf()
    results=[]
    for fig in (2,3):
        for epsg in (32745,32746,32747,3857):
            results.append(fit(fig,epsg,epsg==32745)[0])
    df=pd.DataFrame(results)
    print(df.round(2).to_string(index=False))
    df.to_csv(HOME/'map_fit.csv',index=False,float_format='%.7f')
    test_terrain()
