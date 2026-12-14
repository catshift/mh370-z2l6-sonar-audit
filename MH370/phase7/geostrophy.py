"""Estimate a balanced current from smoothed multi-mission sea level, not total surface velocity."""
from altimeter import *
import imos
from pyproj import Geod
from scipy.interpolate import RectBivariateSpline
from functools import lru_cache
G=Geod(ellps='WGS84')
C=9.80665/(2*7.292115e-5)/1000.
PREFERRED=('M32',125,16)
TRIALS={'all':(PREFERRED,'all',.025,.02),'long':(('M32',160,16),'all',.025,.02),
        'smooth':(('SE',65,16),'all',.025,.02),'short':(('SE',65,9),'all',.025,.02),
        'minus_j2':(PREFERRED,'j2',.025,.02),'minus_c2':(PREFERRED,'c2',.025,.02),'minus_sa':(PREFERRED,'sa',.025,.02),
        'precise':(PREFERRED,'all',.015,.01),'noisy':(PREFERRED,'all',.04,.03)}
GP=CACHE/'balanced'
GP.mkdir(exist_ok=True)
def bins():return pd.read_csv(ROOT/'altimeter_bins.csv')
def model(kind):
    config,drop,noise,orbit=TRIALS[kind]
    q=bins()
    if drop!='all':q=q[q.sat!=drop].copy().reset_index(drop=True)
    return q,config,noise,orbit
@lru_cache(None)
def mean(mode='DM'):
    h=[]
    for day in range(16):
        with Dataset(imos.nc(mode,day)) as d:
            x=d['LONGITUDE'][:].filled(np.nan);y=d['LATITUDE'][:].filled(np.nan)
            i=(x>=83)&(x<=101);j=(y>=-43)&(y<=-28)
            z=d['GSL'][0,j,i].filled(0.)-d['GSLA'][0,j,i].filled(0.)
            h.append(z)
    return RectBivariateSpline(y[j],x[i],np.median(h,axis=0))
def approach(lon,lat,direction):
    # Symmetric displacement in physical east or north, 1 km between the sample positions.
    a=np.full_like(lon,direction,dtype=float);delta=np.full_like(lon,500.,dtype=float)
    u,v,_=G.fwd(lon,lat,a,delta);w,z,_=G.fwd(lon,lat,a,-delta)
    return u,v,w,z
def jac(lon,lat):
    out=[]
    for bearing in [90.,0.]:
        a,b,c,d=approach(lon,lat,bearing)
        u,v=xy(a,b);w,z=xy(c,d)
        out.append(np.column_stack((u-w,v-z)))
    return np.stack(out,axis=1)
def mean_plane(lon,lat,mode='DM'):
    fn=mean(mode)
    h=fn.ev(lat,lon)
    deriv=[]
    for bearing in [90.,0.]:
        a,b,c,d=approach(lon,lat,bearing)
        deriv.append(fn.ev(b,a)-fn.ev(d,c))
    return h,np.column_stack(deriv)
def hydro(grad,lat):
    coeff=C/np.sin(np.deg2rad(lat))
    return np.stack([-grad[...,1]*coeff,grad[...,0]*coeff],axis=-1)
def radial(q,lon,lat,config):
    # Covariances with anomaly and with its two directional derivatives, before the time factor.
    k,L,T=config
    x,y=xy(lon,lat)
    Q=q[['x','y']].to_numpy();U=np.column_stack([x,y])
    d=cdist(U,Q)/L
    R=SIG**2*skernel(d,k)
    if k=='M32':z=-SIG**2*3*np.exp(-np.sqrt(3)*d)/L**2
    else:z=-R/L**2
    M=jac(lon,lat)
    gx=z*(x[:,None]-Q[None,:,0]);gy=z*(y[:,None]-Q[None,:,1])
    a=gx*M[:,0,0,None]+gy*M[:,0,1,None]
    b=gx*M[:,1,0,None]+gy*M[:,1,1,None]
    return R,a,b
def test():
    lon=np.array([92.8,92.6,91.8,90.5,96.5])
    lat=np.array([-35.6,-34.7,-35.3,-32.6,-38.2])
    # A 0.1 m rise toward north over 100 km should drive an eastward component here.
    z=hydro(np.tile([.001,.001],(len(lat),1)),lat)
    assert np.all((z[:,0]>.10)&(z[:,0]<.13)&(z[:,1]==-z[:,0]))
    q=bins().iloc[::13].reset_index(drop=True)
    for conf in [PREFERRED,('SE',65,16)]:
        k,L,T=conf
        r,u,v=radial(q,lon,lat,conf)
        for heading,dz in [(90.,u),(0.,v)]:
            a,b,c,d=approach(lon,lat,heading)
            def cov(x,y):return SIG**2*skernel(cdist(np.column_stack(xy(x,y)),q[['x','y']])/L,k)
            diff=np.max(abs(cov(a,b)-cov(c,d)-dz))
            print('1km centered derivative vs kernel, m/km',k,heading,diff,flush=True)
            assert diff<2.e-8
    print('analytic gradient tests passed',flush=True)
def build(kind):
    path=GP/(kind+'.npz')
    if path.is_file():return
    q,conf,noise,orbit=model(kind)
    t0=time.perf_counter()
    cov=matrix(q,*conf,noise=noise,orbit=orbit)
    alpha=la.solve(cov,q.ssh.values,assume_a='pos',overwrite_a=True,lower=False,check_finite=False)
    del cov
    x=np.arange(840,1001)*.1;y=np.arange(-420,-289)*.1;t=np.arange(32)*.5
    X,Y=np.meshgrid(x,y);lon=X.ravel();lat=Y.ravel()
    v=np.empty((3,len(lon),len(t)))
    timepart=alpha[:,None]*np.exp(-.5*((q.day.to_numpy()[:,None]-t[None,:])/conf[2])**2)
    for j in range(0,len(lon),256):
        sl=slice(j,j+256)
        for i,b in enumerate(radial(q,lon[sl],lat[sl],conf)):
            v[i,sl]=b@timepart
    h,g=mean_plane(lon,lat)
    vec=np.stack((v[1],v[2]),axis=-1)+g[:,None,:]
    vel=hydro(vec,lat[:,None])
    shp=(len(t),len(y),len(x))
    a=v[0].T.reshape(shp)
    b=vel.transpose(1,0,2).reshape(*shp,2)
    assert np.isfinite(b).all() and np.max(abs(b))<2
    np.savez(path,lon=x,lat=y,t=t,sla=a.astype('f'),mdt=h.reshape(shp[1:]),flow=b.astype('f'))
    print('calculated',kind,len(q),round(abs(b).max(),4),round(time.perf_counter()-t0,2),flush=True)
def data(kind,mode='DM'):
    with np.load(GP/(kind+'.npz')) as a:
        x,y,t,z=[a[j] for j in ('lon','lat','t','flow')]
        if mode!='DM':
            X,Y=np.meshgrid(x,y)
            change=mean_plane(X.ravel(),Y.ravel(),mode)[1]-mean_plane(X.ravel(),Y.ravel())[1]
            z=z+hydro(change,Y.ravel()).reshape(*Y.shape,2)[None]
    return t,y,x,z
if __name__=='__main__':
    test()
    if 'test' not in sys.argv:
        for name in (sys.argv[1:] or TRIALS):build(name)
