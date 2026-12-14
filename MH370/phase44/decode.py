"""Esri LERC 2D single-channel decoder, using rasterio's bundled library (or system libLerc)."""
from target import *
import rasterio,ctypes as ct,ctypes.util
from functools import lru_cache
@lru_cache()
def library():
    paths=Path(rasterio.__file__).resolve().parent.parent
    candidates=sum([list((paths/'rasterio.libs').glob(k)) for k in ('Lerc*.dll','libLerc*.so*','libLerc*.dylib')],[])
    lib=ct.CDLL(str(candidates[0]) if candidates else ct.util.find_library('Lerc'))
    intp=ct.c_int
    lib.lerc_getBlobInfo.argtypes=[ct.c_char_p,ct.c_uint,ct.c_void_p,ct.c_void_p,intp,intp]
    lib.lerc_decode.argtypes=[ct.c_char_p,ct.c_uint,intp,ct.c_void_p,intp,intp,intp,intp,ct.c_uint,ct.c_void_p]
    return lib
def raw(data):
    assert data.startswith(b'Lerc2 '),data[:45]
    lib=library()
    info=np.zeros(12,'uint32');ranges=np.zeros(3,'float64')
    assert not lib.lerc_getBlobInfo(data,len(data),info.ctypes.data,ranges.ctypes.data,len(info),len(ranges))
    ver,dt,depth,nx,ny,nb,nvalid,nbytes,nmask=map(int,info[:9])
    assert dt in (1,6) and (depth,nx,ny,nb,nbytes)==(1,256,256,1,len(data)),info
    ok=np.zeros((ny,nx),'uint8');v=np.empty((ny,nx),'float32' if dt==6 else 'uint8')
    assert not lib.lerc_decode(data,len(data),1,ok.ctypes.data,depth,nx,ny,nb,dt,v.ctypes.data)
    assert ok.sum()==nvalid
    if nvalid:assert np.isfinite(v[ok==1]).all()
    return np.where(ok,v,np.nan),ranges
def points(sid,r,c):
    z,rangeinfo=raw(a.get(key(sid,r,c)))
    i,j=np.where((z>0)&np.isfinite(z))
    return pd.DataFrame(dict(lon=-180+(256*c+j+.5)*.01,lat=90-(256*r+i+.5)*.01,h=z[i,j],sliceId=sid))
if __name__=='__main__':
    for k in dict(probes()):
        z,h=raw(a.get(k));p=points(*map(int,k.split('_')[1:]))
        print(k,np.isfinite(z).sum(),h,len(p),p.h.sum(),np.round(p[['lon','lat']].mean().values,3))
