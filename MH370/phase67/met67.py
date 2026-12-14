"""4-D ERA5 on pressure surfaces with height inversion. UTC relative to 7 March 2014 18:00."""
from pathlib import Path
import sys,hashlib
P67=Path(__file__).resolve().parent
sys.path.insert(0,str(P67.parent/'phase66'))
from connect import *
from functools import lru_cache
from scipy.ndimage import map_coordinates
RE=6371000.
GRAV=9.80665
OMEGA=7.292115e-5
@lru_cache()
def sources():
    with np.load(P67/'.cache'/'omega.npz') as archive:
        v=dict(archive)
    manifest=pd.read_csv(P67/'omega.csv')
    for arr,r in zip(v['w'],manifest.itertuples()):
        assert hashlib.sha256(arr.tobytes()).hexdigest()==r.sha256_le_float32
    with np.load(P67.parent/'phase8'/'.cache'/'era8.npz') as u:
        assert np.all(u['hours'][-2:]==[6,7])
        ix=np.searchsorted(u['x'],v['x']);iy=np.searchsorted(-u['y'],-v['y'])
        assert np.array_equal(u['p'][:9],v['p'])
        assert np.array_equal(u['x'][ix],v['x']) and np.array_equal(u['y'][iy],v['y'])
        for k in ['u','v','z','t']:
            v[k]=u[k][-2:,:9,iy[0]:iy[-1]+1,ix[0]:ix[-1]+1].astype(float)
    assert np.all(np.diff(v['z'],axis=1)<0.)
    assert np.allclose(np.diff(v['x']),.25) and np.allclose(np.diff(v['y']),-.25)
    v['w']=v['w'].astype('d')
    v['height']=v['z']/GRAV/(1.-v['z']/(GRAV*RE))
    return v
def scales67(y):
    b=1-sat.E*np.sin(np.deg2rad(y))**2
    return sat.A*1000/np.sqrt(b),sat.A*1000*(1-sat.E)/b**1.5
def weather(t,x,y,height,calc_vertical=True):
    # Geometric height in metres, pressure interpolated in log space between levels.
    v=sources()
    t,x,y,h=np.broadcast_arrays(t,x,y,height)
    shape=x.shape
    hour,lon,lat,z=[a.reshape(-1) for a in (t/3600.-6.,4*(x-v['x'][0]),4*(v['y'][0]-y),h)]
    def field(k,idx,i=lon,j=lat,time=hour):
        return map_coordinates(v[k],np.broadcast_arrays(time,idx,j,i),cval=np.nan,order=1)
    hi=np.full_like(z,8,dtype=int)
    lo=hi*0
    for _ in range(3):
        m=(hi+lo)//2
        higher=field('height',m)>=z
        lo[higher]=m[higher];hi[~higher]=m[~higher]
    h0=field('height',lo);h1=field('height',hi)
    assert np.all(h0>=z-.00001) and np.all(h1<=z+.00001)
    rel=(z-h0)/(h1-h0)
    idx=lo+rel
    assert np.max(abs(field('height',idx)-z))<1.e-5
    u,n,omega,temp=[field(k,idx) for k in ('u','v','w','t')]
    lp=np.log(v['p']*100.)
    pa=np.exp(lp[lo]+rel*(lp[hi]-lp[lo]))
    simple=-omega*287.053*temp/(pa*GRAV)
    wind=simple
    if calc_vertical:
        # w = D z(t,x,y,p)/Dt including vertical pressure velocity in Pa/s.
        e,r=scales67(y.ravel())
        dx=(e+z)*np.cos(y.ravel()*sat.R)*sat.R/4
        dy=(r+z)*sat.R/4
        d=.04
        ax=(field('height',idx,i=lon+d)-field('height',idx,i=lon-d))/(2*d*dx)
        ay=(field('height',idx,j=lat-d)-field('height',idx,j=lat+d))/(2*d*dy)
        dt=(field('height',idx,time=1.)-field('height',idx,time=0.))/3600
        dp=(h1-h0)/(lp[hi]-lp[lo])/pa
        wind=dt+ax*u+ay*n+dp*omega
    out=dict(east=u,north=n,up=wind,hydro=simple,pa=pa,temp=temp)
    assert all(np.isfinite(q).all() for q in out.values())
    return {k:b.reshape(shape) for k,b in out.items()}
if __name__=='__main__':
    print(weather(T1,np.array([88.,89.]),np.array([-37.,-38.]),12192.))
