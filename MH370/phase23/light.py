"""Photometry at the frozen predictions. Keep the same search widths for all aircraft."""
from positions import *
import peaks
import scene
from scipy.stats import median_abs_deviation
from scipy.spatial import cKDTree
def points(x,y,span=.32):
    d=o.read(o.ID,(x-span,y-span,x+span,y+span),['rad','sample','flag','ir'])
    i,j=np.indices(d['rad'].shape).reshape(2,-1)
    p=pd.DataFrame(dict(row=i,col=j,lon=d['x'][j],lat=d['y'][i],
        valid=d['valid'][i,j],sample=d['sample'][i,j],rad=d['rad'][i,j]))
    q=peaks.unique(p)
    return d,q
def axis(x,y,t,u,v):
    az,_,z=G.inv(*np.broadcast_arrays(x,y,u,v))
    da=np.radians(az-t)
    return z*.001*np.cos(da),z*.001*np.sin(da)
def window(f,x,y,label):
    d,q=points(x,y)
    rows=[]
    if not len(q):return rows
    a,b=axis(x,y,f.az,q.lon,q.lat)
    k=np.hypot(a,b)
    cond=[('strip',(abs(a)<=8.)&(abs(b)<=1.8))]+[(str(r),k<=r) for r in (1.5,3,5,10,15)]
    for name,sel in cond:
        if not np.any(sel):continue
        j=np.argmax(np.where(sel,q.rad,-np.inf))
        r=q.iloc[j]
        dist=o.geod(r.lon,r.lat,q.lon,q.lat)
        bg=q.rad.to_numpy(float)[(dist>=3.)&(dist<=10.)]
        z=q[(dist<=1.2)&(dist>0)]
        if len(bg)<200 or not len(z):continue
        s=z.loc[z.rad.idxmax()]
        m=np.median(bg)
        sd=median_abs_deviation(bg,scale='normal')
        iy=np.argmin(abs(d['y']-r.lat));ix=np.argmin(abs(d['x']-r.lon))
        i0=np.argmin(abs(d['y']-y));j0=np.argmin(abs(d['x']-x))
        def at(i,j):return d['cloud'][i,j]
        rows.append(dict(flight=f.flight,model=f.model,kind=label,zone=name,ref_x=x,ref_y=y,
                      km=k[j],along_km=a[j],cross_km=b[j],lag_s=a[j]*1000./(f.kt*KTS),
                      count=int(sel.sum()),bg_n=len(bg),bg=m,noise=sd,x=r.lon,y=r.lat,ncopy=r.pixels,
                      peak=r.rad,excess=r.rad-m,snr=(r.rad-m)/sd,second=s.rad,pair_snr=(s.rad+r.rad-2*m)/(sd*np.sqrt(2.)),
                      is_max=r.rad>=s.rad,sample=r['sample'],cloud=at(iy,ix),cloud_center=at(i0,j0),
                      quality=d['flag'][iy,ix],ir=d['ir'][iy,ix],good=d['good'][iy,ix],
                      shore=scene.shore(np.asarray(r.lon),np.asarray(r.lat))))
    return rows
def measure():
    a=pd.read_csv(D/'fixed.csv')
    archive=pd.read_csv(D/'positions.csv').query("kind=='log'").set_index('flight')
    rows=[]
    for f in a.itertuples():
        r=archive.loc[f.flight]
        for pair in [(f.ground_x,f.ground_y,'ray'),(f.lon,f.lat,'uncorrected'),(r.ground_x,r.ground_y,'archive')]:
            rows.extend(window(f,*pair))
    out=pd.DataFrame(rows)
    out.to_csv(D/'photometry.csv',index=False,float_format='%.10g')
    print(out.query("kind=='ray' and zone in ('strip','1.5')")[['flight','model','zone','km','along_km','cross_km','lag_s','peak','snr','pair_snr','is_max','sample','cloud','shore']].round(3).to_string(index=False))
    print(out.query("zone=='strip'").pivot(index='flight',columns='kind',values='snr').round(3))
if __name__=='__main__':measure()
