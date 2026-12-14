from field import *
sys.path.insert(0,str(ROOT.parent))
from native import library,ptr
import ctypes as ct
from functools import lru_cache
from pyproj import Geod
GEOD=Geod(ellps='WGS84')
MODES={'track':0,'heading':1,'magtrack':2,'magheading':3,'geodesic':4}
OUT='lon lat control u v mach declination gs tas km east north K ground_dist air_dist flag'.split()
KTS=1852/3600
def ncep():
    def read(k):
        p=ROOT.parent/'phase2'/(k+'.txt')
        a=np.array([list(map(float,line.split(',')[1:])) for line in p.read_text().splitlines() if line.startswith('[')])
        assert np.isfinite(a).all()
        return a.reshape(3,3,25,16)
    u,v,t=[read(k) for k in ['uwnd','vwnd','air']]
    return np.ascontiguousarray(np.stack([u,v,t,t*0],axis=-1))
@lru_cache(None)
def resources():
    w=np.load(CACHE/'wx.npy',mmap_mode='r')
    m=ncep()
    d=np.ascontiguousarray(np.load(CACHE/'wmm.npz')['d'])
    assert w.shape==(9,15,245,169,4) and w.dtype==np.float32
    assert d.shape==(3,123,85) and d.dtype==np.float64
    lib=library(ROOT/'fly.cpp',True)
    lib.propagate.argtypes=[ct.c_int]*3+[ct.c_double]+[ct.c_void_p]*6
    lib.propagate.restype=None
    return lib,w,m,d
def leg(t,az=999.,speed=.8,fl=350.,mode='track',turn=0.,fl2=None,speed2=None,
        wind=1.,temp=0.,magidx=0,met=0,offset=0.,east=0.,north=0.):
    mode=MODES[mode] if isinstance(mode,str) else mode
    return (t,mode,az,turn,fl,fl if fl2 is None else fl2,speed,speed if speed2 is None else speed2,
              wind,temp,magidx,met,offset,east,north)
def run(t,x,y,legs,step=100.,jobs=8,validate=True):
    starts=[t,x,y]
    v=np.broadcast_arrays(*starts,*(p for it in legs for p in it))
    a=np.ascontiguousarray(np.stack(v[:3],axis=-1).reshape(-1,3),dtype='d')
    b=np.ascontiguousarray(np.stack(v[3:],axis=-1).reshape(-1,len(legs),15),dtype='d')
    if validate:
        assert step>=.1 and len(legs)>0 and 0<jobs<=24
        assert np.isfinite(a).all() and np.isfinite(b).all() and np.max(abs(a[:,0]))<=50000 and np.max(abs(b[:,:,0]))<=50000
        assert np.isin(b[:,:,[1,10,11]],np.arange(5)).all() and (b[:,:,10]<=2).all() and (b[:,:,11]<=3).all()
        assert (b[:,0,2]<900.).all() and np.all((b[:,:,6]<0)==(b[:,:,7]<0))
        assert not np.any((b[:,:,6]<0)&np.isin(b[:,:,1],[1,3]))
    z=np.empty((len(a),len(legs),16))
    lib,w,m,d=resources()
    lib.propagate(len(a),len(legs),jobs,step,ptr(w),ptr(m),ptr(d),ptr(a),ptr(b),ptr(z))
    if validate:assert np.isfinite(z).all()
    return z
def toframe(q):
    assert q.ndim==2
    v=pd.DataFrame(q,columns=OUT)
    v['track']=np.degrees(np.arctan2(v.u,v.v))%360
    v['heading']=np.degrees(np.arctan2(v.u-v.east,v.v-v.north))%360
    v['gs_kt']=v.gs/KTS;v['tas_kt']=v.tas/KTS
    return v
