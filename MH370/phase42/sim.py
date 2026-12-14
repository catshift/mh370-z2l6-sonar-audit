"""Integration engine and synthetic checks. Time origin is the first grid record (noon UTC)."""
from grid import *
import ctypes as ct
from functools import lru_cache
import netCDF4 as nc
sys.path.insert(0,str(HERE.parent))
from native import library,ptr
from pyproj import Geod
G=Geod(ellps='WGS84')
@lru_cache()
def kernel():
    f=library(HERE/'coupled.cpp',True).paired
    f.restype=None;f.argtypes=[ct.c_int]*4+[ct.c_uint64]+[ct.c_void_p]*4
    return f
def coupled(data,dims,experiments,n,steps=60,dt=.25,seed=43219,threads=10):
    c=np.array([*data.shape[:3],*dims,dt],dtype='d')
    assert data.ndim==4 and data.shape[3]==2 and data.dtype==np.float32 and len(c)==9
    trial=np.ascontiguousarray(experiments,dtype='d')
    assert trial.shape[1]==10 and np.isfinite(trial).all()
    assert trial[:,4].min()>=0 and (trial[:,4].max()+steps*dt)*dims[-1]<=data.shape[0]-1+1.e-7
    out=np.full((len(trial),n,4),np.nan)
    kernel()(len(trial),n,steps,threads,seed,ptr(data),ptr(c),ptr(trial),ptr(out))
    return out
def sep(q):
    return G.inv(*np.moveaxis(q,-1,0))[2]/1000
def flatdist(q):
    x,y,u,v=np.moveaxis(q,-1,0)
    return 111.195*np.hypot((x-u)*np.cos(np.radians((y+v)*.5)),y-v)
def check():
    u=np.zeros((20,23,45,2),'f4')
    spec=[-11,1,-22,1,1]
    n=40000
    trials=[[0,0,0,0,0,250,L,kind,0,0] for L,kind in [(0,0),(1000,1),(5000,2)]]
    a=coupled(u,spec,trials,n)
    dist=flatdist(a)
    assert not np.isnan(a).any() and np.max(dist[1:])==0
    # Common random numbers should make the first particle identical between cases.
    assert np.array_equal(a[0,:,:2],a[1,:,:2]) and np.array_equal(a[0,:,:2],a[2,:,:2])
    # Independent diffusion follows a Rayleigh distribution. RK sphere metric varies slightly near edges.
    p=[.05,.5,.95];q=np.quantile(dist[0],p)
    ray=np.sqrt(-8*250*15*86400*np.log(1-np.array(p)))/1000
    assert np.max(abs(q-ray))<.85
    speed=np.array([.25,.10])
    u[:]=speed
    trial=[[0,0,0,0,0,0,0,0,0,0]]
    z=coupled(u,spec,trial,1)[0,0]
    phi=.10*15*86400/111195
    lam=np.degrees(.25/.10*np.arcsinh(np.tan(np.deg2rad(phi))))
    assert np.max(abs(z[:2]-[lam,phi]))<1.e-6
    # Linear in time, x and y. Compare against direct independent midpoint code.
    k,j,i=np.mgrid[:20,:23,:45]
    u[:,:,:,0]=.12+.002*(i-22)-.003*(j-11)+k*.01
    u[:,:,:,1]=-.06+.004*(i-22)-.008*(j-11)+k*.005
    z1=coupled(u,spec,trial,1)[0,0]
    def flow(x,y,t):
        return np.array([(.12+.002*x-.003*y+.01*t)/np.cos(np.deg2rad(y)),(-.06+.004*x-.008*y+.005*t)])*86400/111195
    pt=np.zeros(2)
    for s in range(60):
        m=pt+flow(*pt,s/4)/8
        pt+=flow(*m,s/4+.125)/4
    assert np.max(abs(pt-z1[:2]))<1.e-6
    # Outside-grid and missing-data checks.
    u[:]=np.nan
    assert np.isnan(coupled(u,spec,trial,1)).all()
    u[:]=0;trial[0][0]=-25
    assert np.isnan(coupled(u,spec,trial,1)).all()
    print('K250 expected',ray.round(3),'observed',q.round(3),'constant',np.round(z[:2]-[lam,phi],10),'linear',np.round(pt-z1[:2],10))
    pd.DataFrame({'p':p,'expected':ray,'observed':q}).to_csv(HERE/'checks.csv',index=False,float_format='%.9f')
def full(case,version,depth):
    raw={}
    for job in jobs([case],[version],[2.5] if depth==2.5 else [12.5,17.5]):
        k=job['kind'];d=job['depth'];a=path(job['key'])
        with nc.Dataset(a) as g:
            v=g[k];v.set_auto_mask(False)
            h=float(g['st_ocean'][0])
            assert len(g['st_ocean'])==1 and abs(h-d)<.02
            assert v.dimensions==('Time','st_ocean','yu_ocean','xu_ocean')
            xx=np.asarray(g['xu_ocean'][:],float);yy=np.asarray(g['yu_ocean'][:],float)
            t=g['Time']
            tt=pd.to_datetime([m.isoformat() for m in nc.num2date(t[:],t.units)])
            z=v[:].astype('f4')[:,0]
            assert abs(np.nanmax(z))<8 and abs(np.nanmin(z))<8
            assert np.max(abs(np.diff(xx)-.1))<.00002 and np.max(abs(np.diff(yy)-.1))<.00002
            if not raw:x=xx;y=yy
            assert np.array_equal(x,xx) and np.array_equal(y,yy)
            raw.setdefault((h,k),[]).append((tt,z))
    fields={}
    for (d,k),vals in raw.items():
        dates=pd.DatetimeIndex(np.concatenate([a for a,b in vals]))
        assert dates.equals(pd.date_range(str(CASES[case][0]),str(CASES[case][1]))+pd.Timedelta(hours=12))
        z=np.concatenate([b for a,b in vals])
        fields.setdefault(k,{})[d]=z
    def interp(f):
        if depth==2.5:return f[2.5]
        low,high=sorted(f)
        assert low<depth<high
        w=(depth-low)/(high-low)
        return f[low]*(1-w)+f[high]*w
    grid=np.stack([interp(fields[k]) for k in ['u','v']],axis=-1)
    assert abs(np.rint(y[0])-y[0])<1e-5 and abs(np.rint(x[0])-x[0])<1e-5
    return grid,[round(y[0]),10,round(x[0]),10,1],dates[0]
if __name__=='__main__':check()
