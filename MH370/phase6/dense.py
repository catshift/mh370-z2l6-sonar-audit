"""5 m union of four mosaics in a common geographic grid. Run-length encoding and topology checks."""
from footprint import *
from proximity import sh,base,enrich
from native import library,ptr
import ctypes as ct,os
import time
from scipy.ndimage import distance_transform_edt
from scipy.spatial import cKDTree
cv2.setNumThreads(1)
step=DX/10.
width,height=NX*10,NY*10
@lru_cache(None)
def lib():
    a=library(HOME/'runs.cpp')
    i=ct.c_int;v=ct.c_void_p
    for name,typ,ret in [('encode',[v,i,i,i,i,v,v],i),('components',[i,v,i,v],i),('merge_tile',[v,i,i,i,i,v,v,v,i],None)]:
        f=getattr(a,name);f.restype=ret;f.argtypes=typ
    return a
def encode(a,j=0):
    assert a.dtype=='u1' and a.ndim==2
    ny,nx=a.shape
    size=max(16384,ny*256)
    while True:
        hist=np.zeros((ny,16),'i4')
        runs=np.empty((size,3),'i4')
        n=lib().encode(ptr(a),nx,ny,j,size,ptr(runs),ptr(hist))
        if n==-2:raise ValueError('invalid flags')
        if n>=0:break
        size*=4
    assert np.all(hist.sum(axis=1)==nx)
    return runs[:n].copy(),hist
def label(runs,diag=True):
    assert runs.dtype=='i4' and runs.shape[1]==3
    p=np.empty(len(runs),'i4')
    n=lib().components(len(runs),ptr(runs),int(diag),ptr(p))
    assert n>=0 and np.sum(p==np.arange(len(p)))==n
    return p,n
def test():
    rng=np.random.default_rng(876)
    for h,w in [(1,5),(2,2),(27,183),(300,500),(1522,377)]:
        for density in [0,.05,.27,.48,.75,1]:
            m=(rng.random((h,w))<density).astype('u1')
            runs,hist=encode(m)
            rebuilt=np.ones_like(m)
            for j,l,r in runs:rebuilt[j,l:r+1]=0
            assert np.array_equal(m,rebuilt)
            for diag in (False,True):
                p,n=label(runs,diag)
                k,q=cv2.connectedComponents(1-m,connectivity=8 if diag else 4)
                assert k-1==n
                ids=q[runs[:,0],runs[:,1]]
                assert np.array_equal(ids,ids[p]) and np.unique(ids).size==n
    print('verified encoder and connected components against OpenCV for 60 grids',flush=True)
def grid(phase=0):
    ox,oy=[(.5,.5),(.25,.75),(.75,.25)][phase]
    return LEFT+(np.arange(width)+ox)*step,TOP-(np.arange(height)+oy)*step
def index(key,r,x,y):
    a=r.transform
    assert r.bounds.left>x[0] and r.bounds.right<x[-1] and r.bounds.bottom>y[-1] and r.bounds.top<y[0]
    table=np.load(HOME/f'blocks_{key}.npz')['support']
    i=np.floor((x-a.c)/a.a).astype('i4')
    j=np.floor((y-a.f)/a.e).astype('i4')
    xb=np.searchsorted(i,np.minimum(r.width,np.arange(table.shape[1]+1)*512))
    yb=np.searchsorted(j,np.minimum(r.height,np.arange(table.shape[0]+1)*512))
    blocks=np.argwhere(table>0)
    b0,b1=yb[blocks[:,0]],yb[blocks[:,0]+1]
    return i%512,j%512,xb,yb,blocks,b0,b1
def run(phase):
    x,y=grid(phase)
    hist=[];runs=[];t0=time.perf_counter()
    rng=np.random.default_rng(935)
    with rio.Env(GDAL_CACHEMAX=420000000),ExitStack() as stack:
        sources=mask_sources(stack)
        assert len(sources)==4
        view={k:index(k,r,x,y) for k,r in sources.items()}
        for t in range(0,height,1024):
            b=min(t+1024,height)
            z=np.zeros((b-t,width),'u1')
            for key,r in sources.items():
                i,j,xb,yb,blocks,b0,b1=view[key]
                for jj,ii in blocks[(b0<b)&(b1>t)]:
                    a=r.read(1,window=bx(r,int(jj),int(ii)))
                    l=int(xb[ii]);u=max(t,int(yb[jj]))
                    w=int(xb[ii+1])-l;h=min(b,int(yb[jj+1]))-u
                    lib().merge_tile(ct.c_void_p(z.ctypes.data+(u-t)*width+l),width,w,h,flag(key),
                                     ptr(i[l:l+w]),ptr(j[u:u+h]),ptr(a),a.shape[1])
            if t//1024%20==0:
                ix=rng.integers(width,size=400);iy=rng.integers(b-t,size=400)
                check=np.zeros(len(ix),'u1')
                for k,r in sources.items():check|=at(r,x[ix],y[iy+t])*flag(k)
                assert np.array_equal(check,z[iy,ix])
                print('check',phase,t,round(time.perf_counter()-t0,1),flush=True)
            a,hist0=encode(z,t)
            hist.append(hist0);runs.append(a)
    q=np.concatenate(runs);h=np.concatenate(hist)
    assert (q[:,2]-q[:,1]+1).sum()==h[:,0].sum()
    print('counts',q.shape,h.shape,h.sum(),flush=True)
    np.savez_compressed(CACHE/f'runs_{phase}.npz',runs=q,hist=h)
    return q,h
def read(phase):
    if not (CACHE/f'runs_{phase}.npz').exists():return run(phase)
    with np.load(CACHE/f'runs_{phase}.npz') as z:return z['runs'],z['hist']
def surfaces(h,phase):
    _,y=grid(phase)
    a=cell_area(y)/100.
    sizes=a@h
    rec=[]
    for i in range(1,16):
        rec.append(dict(phase=phase,code=i,keys=labels(i),exact=sizes[i],incl=sizes[np.arange(16)&i==i].sum()))
    for k in range(1,4):
        rec.append(dict(phase=phase,code=-k,keys=f'at least {k}',exact=sizes[[j.bit_count()==k for j in range(16)]].sum(),
                        incl=sizes[[j.bit_count()>=k for j in range(16)]].sum()))
    q=pd.DataFrame(rec)
    print(q.query('code<0').round(3).to_string(index=False),flush=True)
    q.to_csv(HOME/f'dense_area_{phase}.csv',index=False,float_format='%.6f')
    return q
if __name__=='__main__':
    test()
    for i in map(int,sys.argv[1:] or [0]):
        q,h=read(i);surfaces(h,i)
