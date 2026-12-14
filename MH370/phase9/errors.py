"""Six-hour motions of undrogued GDP records. Include no observations from the held ID."""
from buoys import *
from native import library,ptr
import ctypes as ct
from scipy.spatial.distance import cdist
DUPLICATE=300234060655200
SEED=90737
LENS=[1,4,12,28,56,212]
@lru_cache(None)
def samples6():
    a=data()
    v=np.flatnonzero((a[:-1,1]<53.)&(a[:-1,5]==0)&(a[1:,5]==0)&(a[:-1,1]>a[:-1,4]+1)&
                       (a[:-1,0]!=DUPLICATE)&(a[:-1,0]==a[1:,0])&(a[1:,1]-a[:-1,1]==.25))
    x,y,t=a[v,2],a[v,3],a[v,1]
    X,Y=a[v+1,2],a[v+1,3]
    z=pd.DataFrame(dict(id=a[v,0].astype('int64'),x=x,y=y,t=t,X=X,Y=Y))
    # Keep an inward margin. One 6h step from 68.041 E otherwise exits two flow grids.
    def core(x,y):return (x>=68.25)&(x<=118.15)&(y>=-49.35)&(y<=-10.65)
    return z[core(x,y)&core(X,Y)].sort_values(['id','t']).reset_index(drop=True)
@lru_cache(14)
def errors(field):
    s=samples6()
    e=engine(field)
    p=params(s.x,s.y,s.t,FLOWS['low'],capture=-1)
    z,_=e.positions(p,.25,h=.25,jobs=1)
    dx=(s.X-z[:,0])*np.cos(np.deg2rad(.5*(s.y+s.Y)))*111195.
    dy=(s.Y-z[:,1])*111195.
    assert not np.any(z[:,3]) and abs(dx).max()<1.e5 and abs(dy).max()<1.e5
    return np.column_stack([dx,dy])
@lru_cache(10)
def starts(length):
    s=samples6()
    last=length-1
    ii=np.arange(len(s)-last)
    mask=(s.id.values[ii]==s.id.values[ii+last])&(s.t.values[ii+last]-s.t.values[ii]==last/4.)
    jj=ii[mask]
    groups,first,sizes=np.unique(s.id.values[jj],return_index=True,return_counts=True)
    assert (np.diff(first)>0).all() and len(groups)>=2
    return groups,jj,first,sizes
def draw(n,steps,length,rng,omit=None):
    labels,positions,begins,sizes=starts(length)
    allow=np.arange(len(labels))
    if omit is not None:allow=allow[labels!=omit]
    shape=((steps+length-1)//length,n)
    sel=allow[rng.integers(0,len(allow),size=shape)]
    result=positions[begins[sel]+np.floor(rng.random(size=shape)*sizes[sel]).astype(int)]
    if omit is not None:assert (samples6().id.values[result]!=omit).all()
    return result.astype('i4')
@lru_cache(None)
def shifted():
    fn=library(ROOT/'blocks.cpp',True).shifted
    fn.argtypes=[ct.c_int]*5+[ct.c_void_p]*10
    fn.restype=None
    return fn
def simulate(field,p,length,idx,steps,stride=0,e0=None,jobs=6):
    e=engine(field);err=np.ascontiguousarray(errors(field) if e0 is None else e0,'d')
    p=np.ascontiguousarray(p,'d');idx=np.ascontiguousarray(idx,'i4')
    n=len(p)
    assert p.shape==(n,13) and (p[:,10]==0).all() and np.isfinite(p).all()
    assert idx.shape==((steps+length-1)//length,n) and idx.min()>=0 and idx.max()+length<=len(err)
    assert err.ndim==2 and err.shape[1]==2 and np.isfinite(err).all()
    assert p[:,2].min()>=e.start and p[:,2].max()+steps*.25<=e.end
    z=np.empty((n,4),'d')
    h=np.empty((1+steps//stride,n,2),'f') if stride else None
    shifted()(n,steps,length,stride,jobs,ptr(e.cfg),ptr(e.water),ptr(e.wave),ptr(e.land),ptr(e.near),
        ptr(p),ptr(err),ptr(idx),ptr(z),ptr(h) if stride else None)
    assert np.isfinite(z).all()
    return z,h
def test():
    s=samples6()
    print('N, ids',len(s),s.id.nunique())
    out=[]
    for length in LENS:
        labels,ix,b,n=starts(length)
        q=s.iloc[ix]
        print(length,len(labels),len(ix))
        for f in FIELDS:
            p=params(q.x,q.y,q.t,FLOWS['low'],capture=-1)
            res=simulate(f,p,length,ix[None],length)[0]
            truth=s.iloc[ix+length-1]
            r=hav(res[:,0],res[:,1],truth.X.values,truth.Y.values)
            a=engine(f).positions(p,length*.25)[0]
            z=simulate(f,p,length,ix[None],length,e0=np.zeros((len(s),2)))[0]
            maximum=np.max(abs(a[:,:4]-z))
            assert maximum<1.e-8 and np.max(r)<.00002,(f,length,maximum,np.max(r))
            out.append(dict(field=f,length=length,n=len(ix),buoys=len(labels),null=maximum,self_metre=np.max(r)*1000))
    print('passed')
    pd.DataFrame(out).to_csv(ROOT/'correction_check.csv',index=False)
    v=s.copy()
    for f in FIELDS:
        dx,dy=errors(f).T
        v[f+'_de']=dx;v[f+'_dn']=dy
    v.to_csv(ROOT/'corrections.csv.gz',index=False,float_format='%.5f',compression=dict(method='gzip',mtime=0))
def main():
    test()
if __name__=='__main__':main()
