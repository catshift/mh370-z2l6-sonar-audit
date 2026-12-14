from pathlib import Path
import numpy as np,os,struct
from scipy.ndimage import map_coordinates, distance_transform_edt
os.chdir(Path(__file__).resolve().parent)
def dap(f):
 b=Path(f).read_bytes().split(b'Data:\n')[1];o=0
 def read(kind):
  nonlocal o
  n,m=struct.unpack_from('>ii',b,o);assert n==m;o+=8
  a=np.frombuffer(b,dtype=kind,offset=o,count=n).astype('f8');o+=n*np.dtype(kind).itemsize
  return a
 if str(f).endswith('dods'):
  v=read('>f4');t=(read('>f8')-1877472)/24;y=read('>f4');x=read('>f4')
 else:
  v=read('>i4');v[v==-32768]=np.nan;v*=3.051851e-4;t=read('>f8')-12850;assert read('>f8')[0]==2.5
  y=read('>f8');x=read('>f8')
 assert o==len(b)
 return t,y,x,v.reshape(len(t),len(y),len(x)).astype('f')
def concatenate(suffix):
 vector=[]
 for c in 'uv':
  stack=[]
  for p in sorted(Path().glob(c+'*.'+suffix)):
   t,y,x,V=dap(p);stack.append((t,V))
  t=np.concatenate([k[0] for k in stack]);vector.append(np.concatenate([k[1] for k in stack]))
  if c=='u':t0=t
  else:assert np.array_equal(t,t0)
 return t,y,x,np.stack(vector)
def build():
 tw,yw,xw,w=concatenate('dods');t,y,x,v=concatenate('subset')
 assert tw[0]==0 and tw[-1]>=508 and (np.diff(tw)==.25).all() and np.abs(w).max()<60
 assert t[0]==-6.5 and t[-1]>=508 and np.diff(t).max()<=3.01 and np.nanmax(abs(v))<5
 assert np.allclose(y,np.arange(-45.9,-10.8,.5)) and np.allclose(x,np.arange(45,112.1,.5))
 print('wind',w.shape,'ocean',v.shape,'t',t[[0,-1]],'wind time',tw[[0,-1]],'max',np.nanmax(abs(v)))
 land=np.isnan(v[0,0]);assert (np.isnan(v[0])==land).all() and (np.isnan(v[1])==land).all()
 ind=distance_transform_edt(land,return_distances=False,return_indices=True)
 v[:,:,land]=v[:,:,ind[0][land],ind[1][land]]
 np.savez_compressed('fields.npz',t=t,y=y,x=x,v=v,tw=tw,yw=yw,xw=xw,w=w,land=land)
if __name__=='__main__':build()
