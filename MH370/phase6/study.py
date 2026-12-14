"""Geographic samples, local contrast measures, and positive-control catalogue for GA mosaics."""
from mosaics import *
import pyproj,math
from contextlib import ExitStack
def scales(lat):
    r=np.deg2rad(lat)
    b=1.-.0066943799901413165*np.sin(r)**2
    return 111319.490793*np.cos(r)/np.sqrt(b),111319.490793*(1.-.0066943799901413165)/(b**1.5)
def controls():
    geo=json.loads((HOME.parent/'phase3'/'ga_contacts.geojson').read_text(encoding='utf8'))
    refs=[('IOS-001',89+23/60+5/3600,-37-40/60-18/3600),('IOS-002',88+59/60+14/3600,-37-53/60-28/3600)]
    proj={z:pyproj.Transformer.from_crs(4326,z,always_xy=True) for z in range(32745,32748)}
    sites=[]
    for f in geo['features']:
        x,y=f['geometry']['coordinates']
        a=f['properties']
        item=a['CONTACT_RE']
        easting,northing=a['EASTING'],a['NORTHING']
        mx,my=scales(y)
        d=np.hypot([(x-u)*mx for _,u,v in refs],[(y-v)*my for _,u,v in refs])
        near=refs[np.argmin(d)][0] if d.min()<200 else ''
        reproj={z:math.dist((easting,northing),fn.transform(x,y)) for z,fn in proj.items()}
        epsg=min(proj,key=reproj.get)
        if item.startswith('HH'):origin='AUV'
        elif item.startswith('GP'):origin='Go'
        elif item.startswith(('FD','FE','FS','RM')):origin='Tow'
        else:origin='unknown'
        sites.append(dict(name=item,x=x,y=y,origin=origin,length=a['CONTACT_LE'],width=a['CONTACT_WI'],height=a['CONTACT_HE'],
                          ga_class=a['CONTACT_CL'],revisit=(a['Reacquisit'] or '').strip(),heading=a['HEADING_D'],
                          ref=near,offset_m=d.min() if near else np.nan,epsg=epsg,reproject_m=reproj[epsg]))
    assert len(sites)==43 and sum(bool(p['ref']) for p in sites)==2 and max(p['reproject_m'] for p in sites)<.01
    for tag,x,y in refs:sites.append(dict(name=tag,x=x,y=y,origin='museum',ref=tag))
    return pd.DataFrame(sites)
def window(r,x,y,R=1200.,pixel=5,shift=(0,0)):
    # Nearest-neighbor resampling in a local tangent-plane metric grid, north up.
    mx,my=scales(y)
    n=int(np.ceil(R/pixel))
    xr=(np.arange(-n,n+1)*pixel+shift[0])/mx+x
    yr=y+(shift[1]-np.arange(-n,n+1)*pixel)/my
    return readxy(r,xr,yr)
def readxy(r,x,y):
    a=r.transform
    assert not a.b and not a.d
    ii=np.floor((x-a.c)/a.a).astype(int)
    jj=np.floor((y-a.f)/a.e).astype(int)
    return readij(r,ii,jj)
def readij(r,i,j):
    # Clip and mask in Python to avoid GDAL's boundless VRT resampling at edges.
    x=i[(i>=0)&(i<r.width)]
    y=j[(j>=0)&(j<r.height)]
    if len(x)==0 or len(y)==0:return np.zeros((len(j),len(i)),r.dtypes[0])
    west,east,north,south=x.min(),x.max(),y.min(),y.max()
    data=r.read(1,window=Window(int(west),int(north),int(east-west+1),int(south-north+1)))
    xx=np.clip(i-west,0,east-west);yy=np.clip(j-north,0,south-north)
    z=data[np.ix_(yy,xx)]
    z[:,(i<0)|(i>=r.width)]=0;z[(j<0)|(j>=r.height)]=0
    return z
def local(a,h):
    return cv2.boxFilter(a,cv2.CV_32F,(2*h+1,2*h+1),normalize=False,borderType=cv2.BORDER_CONSTANT)
def surround(a):
    return local(a,25)-local(a,6)
def contrast(q,key):
    e,v=strength(q,key)
    w=v.astype('f')
    n=surround(w)
    def stats(z,m):
        count=surround(m)
        avg=surround(z)/np.maximum(count,1)
        sd=np.sqrt(np.maximum(16.,surround(z*z)/np.maximum(count,1)-avg*avg))
        return avg,sd,count
    # Approx. 65 m inner and 255 m outer box widths. Drop strong echoes and shadows before the second pass.
    mu,sig,_=stats(e,w)
    keep=(np.abs(e-mu)<2.5*sig)&v
    mean,spread,ns=stats(e*keep,keep.astype('f'))
    valid=v&(n>=(51*51-13*13)*.65)&(ns>=(51*51-13*13)*.5)&(local(w,1)>=9)
    pixel=np.where(valid,(e-mean)/spread,-100.).astype('f')
    score=np.where(valid,(local(e,1)/9-mean)/spread,-100.).astype('f')
    group=np.where(valid,local((pixel>=2.5).astype('f'),7),-100).astype('f')
    return score,pixel,group,valid
def opens(stack,available=None):
    return {k:stack.enter_context(rio.open(tif(k))) for k in (available or keys())}
def mask_sources(stack):
    return {k:stack.enter_context(rio.open(mask_tif(k))) for k in keys() if mask_tif(k).exists()}
def values():
    a=controls()
    print(a[a.offset_m.notna()][['name','ref','offset_m']])
    a.to_csv(HOME/'controls.csv',index=False,float_format='%.8f')
    return a
if __name__=='__main__':values()
