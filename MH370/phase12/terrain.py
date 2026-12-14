"""Hold out the unpainted bathymetric background in the 2024 slide.
An image coordinate u in the grey-edge fit predicts u + d in the source image.
All shifts use identical ground cells and exclude drawings.
"""
from register import *
from netCDF4 import Dataset
from scipy.ndimage import gaussian_filter
import rasterio
from rasterio.warp import reproject
from affine import Affine
from concurrent.futures import ThreadPoolExecutor
URL={"srtm.nc":"https://coastwatch.pfeg.noaa.gov/erddap/griddap/srtm15plus.nc?z[(-39):2:(-30)][(87):2:(102)]","noaa.nc":"https://oceanwatch.pifsc.noaa.gov/erddap/griddap/ETOPO_2022_v1_60s.nc?z[(-39):1:(-30)][(87):1:(102)]","srtm1.nc":"https://upwell.pfeg.noaa.gov/erddap/griddap/etopo180.nc?altitude[(-39):1:(-30)][(87):1:(102)]"}
SHA={'srtm':'fb4736623fefd94ffea2dea8750ae361f54185fa370d47953088e5803db3b6d6',
     'srtm1':'a09575a6a19e02a0d7705e2974f09f81709af4fe9f27efa715444e5b1d3d8c6f',
     'noaa':'48ee863ee16a33ef75e7fdf5258611be6817b0824c13c45ee575670084c2d60a'}
def depth(field):
    w,system=use()
    if field=='ga':
        p=ROOT.parent/'phase2/Southern_Indian_Ocean__MH370__Bathymetry_2017_150m_MSL_cog.tif'
        x0,y0=Transformer.from_crs(4326,system,always_xy=True).transform(*IG)
        m=np.linalg.inv(mat(w))*1000.
        x,y=np.array([x0,y0])-m@(w[:2]+.5)
        tr=Affine(m[0,0],m[0,1],x,m[1,0],m[1,1],y)
        with rasterio.open(p) as ds:
            return reproject(rasterio.band(ds,1),np.empty(SIZE[::-1],'f4'),dst_crs='EPSG:32746',
              dst_transform=tr,dst_nodata=0,resampling=rasterio.enums.Resampling.average)[0].astype(float)
    f=CACHE/(field+'.nc')
    if not f.exists():
        r=requests.get(URL[f.name],timeout=95)
        r.raise_for_status()
        f.write_bytes(r.content)
    with Dataset(str(f)) as ds:
        u,v,z=[np.array(ds.variables[k][:]) for k in ['longitude','latitude','altitude' if field=='srtm1' else 'z']]
        assert hashlib.sha256(z.tobytes()).hexdigest()==SHA[field]
    p=np.indices(SIZE[::-1]).reshape(2,-1)[::-1].T
    a,b=base.ll(*px_to_map(p,w,system).T)
    cc=np.array([(b-v[0])/(v[1]-v[0]),(a-u[0])/(u[1]-u[0])])
    return map_coordinates(z.astype(float),cc,order=1,cval=0.).reshape(SIZE[::-1])
R=14
def areas():
    y,x=np.indices(SIZE[::-1])
    im=np.zeros(SIZE[::-1],np.uint8)
    cv2.fillPoly(im,[np.array([[0,650],[220,463],[288,396],[277,379],[485,183],[508,201],[715,0],
               [834,0],[814,40],[588,287],[610,308],[399,519],[371,495],[300,560],[321,571],
               [153,720],[0,720]],np.int32)],1)
    for x1,y1,x2,y2 in [(33,29,303,86),(171,621,426,670),(535,436,984,542),(454,449,552,498),(486,287,570,320)]:
        im[y1:y2,x1:x2]=1
    im[:,[0,-1]]=1;im[[0,-1]]=1
    # protect diagonals under a 14 x 14 px shift, plus at least 20 px for colour filtering
    use=distance_transform_edt(im==0)>40
    return np.where(use,1+(x+y>731).astype(int)*2+(x-y>160),0)
def texture(q,s):
    def filt(a):return gaussian_filter(q,(a,a,0) if q.ndim==3 else a)
    return filt(s)-filt(s*4.)
def compare(field,z,scale,q,area,step=3):
    # Centered regression of RGB bandpass on filtered terrain and its two gradients.
    ok=z<-10.
    if field=='ga':
        support=gaussian_filter(ok.astype(float),scale*4.)
        h=gaussian_filter(z,scale)/np.maximum(gaussian_filter(ok.astype(float),scale),1.e-6)
        h-=gaussian_filter(z,scale*4.)/np.maximum(support,1.e-6)
        ok&=(support>.78)&(distance_transform_edt(ok)>scale*2.1)
    else:
        h=texture(z,scale)
        ok&=distance_transform_edt(ok)>8*scale
    gy,gx=np.gradient(h)
    z=np.dstack([h,gx,gy]).astype(float)
    data=[]
    names=['NW_south','NW_north','SE_south','SE_north']
    for part in range(1,5):
        yy,xx=np.nonzero((area==part)&ok)
        keep=(yy%step==0)&(xx%step==0)
        y,x=yy[keep],xx[keep]
        if len(y)<65:continue
        m=np.c_[np.ones(len(y)),z[y,x]]
        mi=np.linalg.inv(m.T@m)
        shifts=np.arange(-R,R+1)
        dx,dy=np.meshgrid(shifts,shifts)
        out=[]
        for offx,offy in zip(dx.ravel(),dy.ravel()):
            a=q[y+offy,x+offx]
            my=m.T@a
            yy=a.T@a
            cross=np.sum(my*(mi@my),axis=0)-my[0]**2/len(y)
            total=np.diag(yy)-my[0]**2/len(y)
            out.append(np.r_[cross,total])
        out=np.array(out)
        data.append((part,names[part-1],len(y),out))
    assert data
    data.append((0,'whole',sum(n for i,nm,n,o in data),sum(o for i,nm,n,o in data)))
    rows=[]
    for part,name,n,o in data:
        df=pd.DataFrame(dict(field=field,sigma=scale,region=name,n=n,dx=dx.ravel(),dy=dy.ravel(),
            r2=o[:,:3].sum(1)/o[:,3:].sum(1),red=o[:,0]/o[:,3],green=o[:,1]/o[:,4],blue=o[:,2]/o[:,5]))
        rows.append(df)
    return pd.concat(rows,ignore_index=True)
def run():
    bg=areas()
    print('region pixels',np.bincount(bg.ravel()),flush=True)
    q={k:texture(photo(),k) for k in [.85,2.5]}
    tasks=[]
    with ThreadPoolExecutor(4) as pool:
        for field in ['ga','srtm','srtm1','noaa']:
            z=depth(field)
            for k,v in q.items():
                tasks.append(pool.submit(compare,field,z,k,v,bg,2 if field=='ga' else 3))
        raw=pd.concat([t.result() for t in tasks],ignore_index=True)
    raw.to_csv(ROOT/'terrain.csv.gz',compression=dict(method='gzip',mtime=0),index=False,float_format='%.8f')
    x,y=np.round(ANCHOR-use()[0][:2]).astype(int)
    keys=['field','sigma','region','n']
    best=raw.loc[raw.groupby(keys).r2.idxmax()].copy()
    for name,xx,yy in [('zero',0,0),('anchor',x,y),('opposite',-x,-y)]:
        part=raw.loc[(raw.dx==xx)&(raw.dy==yy),keys+['r2']]
        best=best.merge(part.rename(columns={'r2':name}),on=keys)
    best.to_csv(ROOT/'terrain_summary.csv',index=False,float_format='%.7f')
    print(best.query('region=="whole"').drop(columns=['region','red','blue','green']).round(4).to_string(index=False))
if __name__=='__main__':run()
