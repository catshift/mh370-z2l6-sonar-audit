"""Topographic interposition under specified geometry only. No model of returned lightness."""
from pathlib import Path
import sys
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent/'phase50'))
from check import *
HERE51=HOME
CACHE51=HERE51/'.cache';CACHE51.mkdir(exist_ok=True)
from scipy.ndimage import uniform_filter
from terrain import region as windowed
DEGREES=np.r_[np.arange(16)*22.5,143,323,120,300]
LENGTH=np.array([500,1000,1250])
@lru_cache()
def exe():
    f=library(HERE51/'visibility.cpp',True).rays
    f.argtypes=[ct.c_int]*6+[ct.c_void_p]*7;f.restype=None
    return f
def compute(z,x,y,dx,dy,ends):
    assert len(y)==dx.shape[0] and dx.shape==dy.shape
    assert 1<ends[0] and min(np.diff(ends))>0
    assert min(x)>np.max(np.abs(dx))*ends[-1] and min(y)>np.max(np.abs(dy))*ends[-1]
    assert max(x)+np.max(np.abs(dx))*ends[-1]+1<z.shape[1] and max(y)+np.max(np.abs(dy))*ends[-1]+1<z.shape[0]
    nr,na=dx.shape;nc=len(x)
    out=np.empty((len(ends),na,nr,nc),'f')
    args=[np.ascontiguousarray(t,dtype) for t,dtype in zip([z,x,y,dx,dy,ends],['f','d','d','d','d','i'])]
    exe()(nr,nc,z.shape[1],na,int(ends[-1]),len(ends),*[ptr(a) for a in args],ptr(out))
    return out
def test():
    yy,xx=np.mgrid[:31,:41]
    x=np.arange(15.,17.,.5);y=np.arange(14.,16.,.5)
    dx=np.ones((len(y),2))*np.array([1,-1]);dy=dx*0
    ends=[4,8,12]
    for z in (yy+xx*2.25,yy*0-1000):
        q=compute(z,x,y,dx,dy,ends)
        assert np.max(abs(q))<1e-6
    v=yy*0.-3000;v[:,19]+=100
    t=compute(v,x,y,dx,dy,ends)
    assert t[0,0,0,0]==-100 and t[1,0,0,0]==200 and t[2,0,0,0]==300 and (t[:,1]==0).all()
    v[:,23]=np.nan
    t=compute(v,x,y,dx,dy,ends)
    assert not np.isfinite(t[1:,0,:,0]).any() and np.isfinite(t[0,0,:,0]).all()
    print('horizontal, linear, ridge and missing terrain passed',flush=True)
def model(smooth=1,step=25):
    x,y=lattice()
    table=relative(x,y)
    with rio.open(DEPTH) as f:v,ix,iy=windowed(f,x,y,30)
    if smooth>1:
        den=uniform_filter(np.isfinite(v).astype('f'),size=smooth)
        v=uniform_filter(np.nan_to_num(v),size=smooth)/np.maximum(.1,den)
        v[den<.99]=np.nan
    theta=np.deg2rad(DEGREES)
    dx=step*np.sin(theta)/150/table[0][:,None]
    dy=-step*np.cos(theta)/150/table[1][:,None]
    start=time.time()
    res=compute(v,ix,iy,dx,dy,LENGTH//step)
    print('computed',smooth,res.shape,round(time.time()-start,1),flush=True)
    return res
def spot_check(arr):
    # Compare straight paths in the locally scaled coordinates to exact geodesic samples.
    rng=np.random.default_rng(2247)
    x,y=lattice()
    with rio.open(DEPTH) as f:
        q,ix,iy=windowed(f,x,y,30)
    j,i=rng.integers(0,len(x),(2,5000))
    b=rng.integers(0,len(DEGREES),len(i))
    x0,y0=MERC.transform(x[0],y[0])
    rows=[]
    for idx,dist in enumerate(LENGTH):
        s=np.arange(0,dist+1,25)
        u,p,_=G.fwd(*[v.ravel() for v in np.broadcast_arrays(x[i,None],y[j,None],DEGREES[b,None],s[None,:])])
        e,n=MERC.transform(u,p)
        h=sample(q,np.array([iy[0]-(n-y0)/150,ix[0]+(e-x0)/150]),order=1).reshape(len(j),len(s))
        dz=h-h[:,0,None]
        predicted=(dz[:,1:-1]*dist/s[None,1:-1]).max(1)-dz[:,-1]
        val=arr[idx,b,j,i]
        err=np.abs(predicted-val)
        ok=np.isfinite(err)
        row=dict(distance=dist,total=err.size,both=ok.sum(),missing_diff=(np.isfinite(predicted)!=np.isfinite(val)).sum(),
                 med=np.nanmedian(err),p99=np.nanpercentile(err,99),mx=np.nanmax(err))
        for v in [50,100,150]:row['n'+str(v)]=((predicted[ok]>v)!=(val[ok]>v)).sum()
        rows.append(row)
    pd.DataFrame(rows).to_csv(HERE51/'check.csv',index=False,float_format='%.7f')
    print(rows,flush=True)
def name(smooth=1,step=25):return CACHE51/f'rays_{smooth}_{step}.npy'
def load(smooth=1,step=25):
    path=name(smooth,step)
    if not path.exists():
        arr=model(smooth,step)
        np.save(path,arr)
    return np.load(path,mmap_mode='r')
if __name__=='__main__':
    test()
    if 'test' not in sys.argv:
        q=load()
        spot_check(q)
        load(3)
        load(1,50)
