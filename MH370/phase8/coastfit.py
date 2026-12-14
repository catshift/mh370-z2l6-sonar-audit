"""Estimate a nadir camera from coastline silhouettes alone. No satellite/radar markers used."""
from signals import *
import sys,cv2
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from functools import lru_cache
from pyproj import Geod
sys.path.insert(0,str(ROOT.parent/'phase5'))
import coasts
G=Geod(ellps='WGS84')
RAD=np.pi/180.
# Approximate starts from image status bars. xref id, lon, lat, eye altitude, nominal focal length.
STARTS=[(437,99.8993,5.2287,1003.6,589.),(455,97.2086,6.1799,501.16,589.)]
def image(j):
    with fitz.open(fetch('springer')) as d:
        data=d.extract_image(STARTS[j][0])['image']
        im=cv2.imdecode(np.frombuffer(data,'u1'),cv2.IMREAD_COLOR)
    assert im.shape==(426,680,3)
    return im
@lru_cache(None)
def coast():
    old=coasts.W,coasts.S,coasts.E,coasts.N
    try:
        coasts.W,coasts.S,coasts.E,coasts.N=92,-1,107,11
        pieces=[]
        for idx,pts in coasts.read():
            a=pts[(pts[:,0]>92)&(pts[:,0]<107)&(pts[:,1]>-1)&(pts[:,1]<11)]
            if len(a)<16 or np.ptp(a,axis=0).max()<.045:continue
            pieces.append(a)
    finally:coasts.W,coasts.S,coasts.E,coasts.N=old
    xy=np.vstack(pieces)
    _,k=np.unique(np.floor(xy/.004),axis=0,return_index=True)
    return xy[k,0],xy[k,1]
def geocentric(x,y,sphere=False):
    r=RAD
    e2=0. if sphere else .0066943799901413165
    z=np.sin(y*r)
    N=(6371. if sphere else 6378.137)/np.sqrt(1-e2*z*z)
    rho=N*np.cos(y*r)
    return np.stack([rho*np.cos(x*r),rho*np.sin(x*r),N*(1-e2)*z],axis=-1)
def params(j,b):
    # Units: center offset km, fractional magnification per mille, rotation in mrad.
    a,x,y,h,f=STARTS[j]
    dx,dy,mag,angle=b[:4]
    return x+dx/110.6,y+dy/110.6,h,f*(1+mag/1e3),angle/1000
def project_from_xyz(j,b,xyz,sphere=False):
    x,y,h,f,angle=params(j,b)
    d=xyz-geocentric(x,y,sphere)
    s,c=np.sin(x*RAD),np.cos(x*RAD)
    v,u=np.sin(y*RAD),np.cos(y*RAD)
    e=-s*d[...,0]+c*d[...,1]
    n=-v*(c*d[...,0]+s*d[...,1])+u*d[...,2]
    depth=h-(u*(c*d[...,0]+s*d[...,1])+v*d[...,2])
    px=f*(e*np.cos(angle)-n*np.sin(angle))/depth
    py=f*(e*np.sin(angle)+n*np.cos(angle))/depth
    if len(b)>4:py*=1+b[4]*.001
    return np.stack([px+339.5,212.5-py],axis=-1)
def project(j,b,lon,lat,sphere=False):
    return project_from_xyz(j,b,geocentric(lon,lat,sphere),sphere)
def inverse(j,b,i,r,sphere=False):
    x,y,h,f,_=params(j,b)
    lon=x+(i-339.5)*h/f/110.6;lat=y+(212.5-r)*h/f/110.6
    for _ in range(6):
        pred=project(j,b,lon,lat,sphere)
        lon=lon+(i-pred[...,0])*h/f/110.6
        lat=lat-(r-pred[...,1])*h/f/110.6
    assert np.max(np.abs(project(j,b,lon,lat,sphere)-np.stack([i,r],axis=-1)))<.0001
    return lon,lat
def boundary(j,threshold=12):
    # Sea shows more blue than green. Suppress one-pixel lettering and track strokes.
    b,g,r=cv2.split(image(j).astype('f'))
    m=(b-g>threshold).astype('u1')
    m=cv2.morphologyEx(m,cv2.MORPH_CLOSE,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(5,5)))
    m=cv2.morphologyEx(m,cv2.MORPH_OPEN,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(3,3)))
    dist=lambda v:cv2.distanceTransform(v,cv2.DIST_L2,cv2.DIST_MASK_PRECISE)
    return (dist(m)-dist(1-m)-m+.5).astype('d')
def residual(d,p):
    return map_coordinates(d,(p[:,1],p[:,0]),order=1,mode='nearest')
def solve(j,threshold=12,sphere=False,drop=-1,aspect=False):
    lon,lat=coast()
    b=np.zeros(5 if aspect else 4)
    xyz=geocentric(lon,lat,sphere)
    screen=project_from_xyz(j,b,xyz,sphere);i,r=screen.T
    ok=(i>12)&(i<665)&(r>9)&(r<403)
    test=((i[ok]//90+3*(r[ok]//78)).astype(int)%5)==drop
    xyz=xyz[ok]
    d=boundary(j,threshold)
    def f(b):
        loc=project_from_xyz(j,b,xyz,sphere)
        return residual(d,loc)[~test]
    for scale in (5.,2.,1.2):
        sol=least_squares(f,b,loss='cauchy',f_scale=scale,max_nfev=70,xtol=1.e-9)
        b=sol.x
    final=project_from_xyz(j,b,xyz,sphere)
    vals=residual(d,final)
    row=dict(figure=['4.1','4.3'][j],threshold=threshold,sphere=int(sphere),drop=drop,aspect=int(aspect),
             origin_e_km=b[0],origin_n_km=b[1],scale_ppt=b[2],rotation_mrad=b[3],yscale_ppt=b[4] if aspect else 0)
    for tag,k in [('fit',~test),('test',test)]:
        if k.any():
            v=abs(vals[k])
            row.update({tag+'_n':len(v),tag+'_mad':np.median(v),tag+'_p80':np.percentile(v,80),
                        tag+'_within2':np.mean(v<=2.)})
    return row,b
def main():
    rows=[]
    for j in range(2):
        for thresh in (12,0,24):
            for sphere,aspect in [(False,False),(True,False),(False,True)]:
                for drop in ([-1]+list(range(5)) if (thresh==12 and not sphere and not aspect) else [-1]):
                    t,b=solve(j,thresh,sphere,drop,aspect)
                    rows.append(t)
                    if drop==-1:
                        print(j,thresh,sphere,aspect,b.round(3),round(t['fit_mad'],3),round(t['fit_within2'],2),flush=True)
    table=pd.DataFrame(rows)
    table.to_csv(ROOT/'coast_registration.csv',index=False,float_format='%.8f')
if __name__=='__main__':main()
