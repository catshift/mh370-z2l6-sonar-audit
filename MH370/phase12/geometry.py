"""Numerical registration of the 2024 Ocean Infinity briefing map.
Use the grey 2014-17 coverage silhouette only. No new survey data."""
from pathlib import Path
import sys,hashlib,requests,cv2,json
import numpy as np,pandas as pd
from PIL import Image
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates,distance_transform_edt
from scipy.optimize import least_squares
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'phase10'))
from regions import base,st,sh,arc
from scenarios import visible
from pyproj import Transformer,CRS
IG=(93.7875,-34.2342)
IGXY=np.array(base.xy(*IG))
SIZE=(1059,720)
ANCHOR=np.array([475.,305.])
SOURCE='https://mh370.radiantphysics.com/wp-content/uploads/2024/03/'
HASH={'searcharea-1.png':'f4ba97a9dc523107d9344bc86c6a41c62452678767bd229c1b45369b60afd083',
      'searcharea.png':'fbd58ff7440e2e90a1ecaf6a2bb1563f81cc801898984716768fbade0804ecce'}
cv2.setNumThreads(1)
@lru_cache(2)
def photo(name='searcharea-1.png'):
    f=CACHE/name
    if not f.is_file():
        r=requests.get(SOURCE+name,timeout=60)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==HASH[name]
        f.write_bytes(r.content)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==HASH[name]
    return np.asarray(Image.open(f).convert('RGB')).astype(float)
def main_shape(mask,closing,opening=0):
    v=mask.astype('u1')
    for n,k in [(closing,cv2.MORPH_CLOSE),(opening,cv2.MORPH_OPEN)]:
        if n:
            elem=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(2*n+1,2*n+1))
            v=cv2.morphologyEx(v,k,elem)
    poly=max(cv2.findContours(v,cv2.RETR_EXTERNAL,cv2.CHAIN_APPROX_NONE)[0],key=cv2.contourArea)
    out=np.zeros_like(v)
    cv2.drawContours(out,[poly],0,1,-1)
    return out,poly[:,0].astype(float)
def masks():
    im=photo()
    r,g,b=im.transpose(2,0,1)
    grey=(np.ptp(im,axis=2)<27)&(np.max(abs(im-156.),axis=2)<31)
    cyan=(np.linalg.norm(im-[103,160,182],axis=2)<30)
    dark=im.max(axis=2)<86.
    return grey,cyan,dark
# Hand-read margins on the grey/blue border. No blue outer edge is a control.
CONTROL=np.array([(0,651),(217,469),(233,485),(326,402),(331,406),(344,393),(341,388),(374,357),
 (377,361),(382,356),(393,366),(426,334),(431,335),(486,282),(510,262),(514,265),
 (515,259),(532,242),(536,243),(542,235),(635,141),(661,169),(495,335),(481,340),(472,339),
 (478,347),(458,364),(455,365),(450,378),(454,383),(284,542),(284,545),(277,551),
 (282,553),(286,551),(286,557),(291,555),(299,564),(304,560),(309,557),(308,566),(316,567),
 (313,574),(258,623),(204,667),(147,719),(0,719),(0,651)],float)
def sample(line,step=1.):
    return np.array(sh.segmentize(sh.LineString(line),step).coords)
def clear(a):
    x,y=a.T
    return (x>6)&(y>7)&(x<SIZE[0]-7)&(y<SIZE[1]-7)&~((x>=168)&(x<=430)&(y>615)&(y<675))&~((x>466)&(x<567)&(y>288)&(y<322))
def controls(kind='ink'):
    p=sample(CONTROL,.65);p=p[clear(p)]
    grey,_,dark=masks()
    if kind=='manual':return p
    if kind=='gray':
        a=main_shape(grey,4)[1]
        return a[clear(a)&(cKDTree(p).query(a)[0]<=5.)]
    assert kind=='ink'
    # Estimate centre of the dark stroke along each local perpendicular without using geodata.
    tangent=p[2:]-p[:-2];tangent/=np.maximum(.0001,np.linalg.norm(tangent,axis=1))[:,None]
    normal=tangent[:,::-1]*[-1,1]
    offsets=np.linspace(-4.,4.,41)
    q=p[1:-1,None,:]+normal[:,None,:]*offsets[None,:,None]
    value=map_coordinates(photo().mean(axis=2),q[:,:,::-1].transpose(2,0,1),order=1)
    weights=np.maximum(0.,105.-value)*np.exp(-.5*(offsets/3.)**2)
    delta=(weights@offsets)/np.maximum(weights.sum(1),.0001)
    ok=(weights.sum(1)>50)&(np.linalg.norm(p[2:]-p[:-2],axis=1)<2.)
    return (p[1:-1]+delta[:,None]*normal)[ok]
STEP=.25
def raster():
    file=CACHE/'early.npy'
    if file.exists():return np.load(file)
    m=st.Measure(0)
    vx=np.arange(-600,350,STEP)+IGXY[0]
    vy=np.arange(255,-475,-STEP)+IGXY[1]
    z=np.empty((len(vy),len(vx)),'u1')
    for j in range(0,len(vy),45):
        X,Y=np.meshgrid(vx,vy[j:j+45])
        lon,lat=base.ll(X.ravel(),Y.ravel())
        z[j:j+45]=visible(m,lon,lat).reshape(X.shape)
    np.save(file,z)
    return z
@lru_cache(6)
def surface(blur=1.):
    z=raster()
    m,v=main_shape(z,round(blur/STEP),round(blur/STEP))
    xy=v*[STEP,-STEP]+[-600.,255.]+IGXY
    return xy
def outline():
    # Secondary control using Lilani's full traced public coverage. No OI18 layer involved.
    p=sh.from_geojson((ROOT.parent/'atsb-2014-2017-all-coverage.geojson').read_text(encoding='utf8'))
    a=sh.get_parts(sh.get_parts(p)[0])
    z=a[sh.area(a).argmax()]
    g=sh.Polygon(np.column_stack(base.xy(*np.array(z.exterior.coords).T)))
    z=sh.make_valid(g).buffer(.5).buffer(-1.).buffer(.5)
    z=max(sh.get_parts(z),key=lambda t:t.area)
    return np.array(sh.segmentize(z.exterior,.25).coords)
def xy_to_proj(xy,system):
    if system=='local':return xy-IGXY
    if isinstance(system,int):
        f=Transformer.from_crs(4326,system,always_xy=True)
        x,y=f.transform(*base.ll(*np.asarray(xy).T))
        return (np.column_stack([x,y])-f.transform(*IG))*.001*(np.cos(np.deg2rad(IG[1])) if system==3857 else 1.)
    if system=='degrees':
        lon,lat=base.ll(*np.asarray(xy).T)
        return (np.column_stack([lon,lat])-IG)*[92.1,110.92]
    raise KeyError(system)
def proj_to_xy(a,system):
    if system=='local':return a+IGXY
    if isinstance(system,int):
        f=Transformer.from_crs(4326,system,always_xy=True)
        b=Transformer.from_crs(system,4326,always_xy=True)
        cart=f.transform(*IG)+a*1000./(np.cos(np.deg2rad(IG[1])) if system==3857 else 1.)
        return np.column_stack(base.xy(*b.transform(*cart.T)))
    if system=='degrees':
        g=a/[92.1,110.92]+IG
        return np.column_stack(base.xy(*g.T))
    raise KeyError(system)
def mat(x):
    if len(x)==3:return np.array([[x[2],0.],[0.,-x[2]]])
    if len(x)==4:return np.array([[x[2],x[3]],[x[3],-x[2]]])
    if len(x)==5:return np.array([[x[2],x[3]],[x[3],-x[4]]])
    if len(x)==6:return np.array([[x[2],x[3]],[x[4],-x[5]]])
    raise ValueError()
def map_to_px(xy,w,system):
    return xy_to_proj(xy,system)@mat(w).T+w[:2]
def px_to_map(p,w,system):
    return proj_to_xy((p-w[:2])@np.linalg.inv(mat(w)).T,system)
def start(n=4):
    return {3:[475.,305.,1.05],4:[475.,305.,1.05,0.],5:[475.,305.,1.05,0.,1.05],6:[475.,305.,1.05,0.,0.,1.05]}[n]
def fit(obs,line,system='local',n=4,init=None):
    # Point to segment ICP, robust loss at 2 pixels. Source line sampled at ~250 m.
    a=xy_to_proj(line,system)
    tree=cKDTree(a)
    def err(x):
        d=(obs-x[:2])@np.linalg.inv(mat(x)).T
        k=tree.query(d)[1]
        # Snap to source polyline segments instead of individual subsampled vertices.
        e=a[(k+1)%len(a)]-a[k];w=a[(k-1)%len(a)]-a[k]
        def dist(v):
            t=np.clip(((d-a[k])*v).sum(1)/np.maximum((v*v).sum(1),1.e-12),0.,1.)
            return np.linalg.norm(d-a[k]-v*t[:,None],axis=1)
        return np.minimum(dist(e),dist(w))
    x0=start(n) if init is None else init
    return least_squares(err,x0,loss='soft_l1',f_scale=2.,x_scale='jac',max_nfev=95).x
def check():
    ob=controls()
    a=surface()
    print('obs',len(ob),'line',len(a),np.round(a.ptp(0) if hasattr(a,'ptp') else np.ptp(a,axis=0),1))
    for system in ['local',32746,3857]:
        w=fit(ob[::3],a,system)
        dist=cKDTree(map_to_px(a,w,system)).query(ob)[0]
        print(system,np.round(w,5),np.quantile(dist,[.5,.8,.95,1]).round(2),flush=True)
if __name__=='__main__':check()
