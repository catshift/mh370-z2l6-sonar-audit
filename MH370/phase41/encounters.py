"""All simultaneous 6h GDP positions within 10 km, including antimeridian and poles."""
from archive import *
from pyproj import Geod
from scipy.spatial import cKDTree
G=Geod(ellps='WGS84')
N=21600
def observations():
    for name,key in [('t','time'),('x','lon'),('y','lat')]:
        p=CACHE/(name+'.npy')
        if not p.exists():
            raw=read(key)
            assert np.isfinite(raw).all()
            q=raw/N if key=='time' else raw*1000
            assert np.max(np.abs(q-np.rint(q)))<.00001
            a=np.rint(q).astype('i4')
            np.save(p,a)
        else:a=np.load(p,mmap_mode='r')
        yield a
def geodesic(x,y,u,v):
    return G.inv(x,y,u,v)[2]/1000
def groups():
    t,x,y=observations()
    assert np.max(np.abs(x))<=180000 and np.max(np.abs(y))<=90000
    limits=np.r_[0,np.cumsum(read('rowsize'),dtype='i8')]
    assert len(t)==len(x)==len(y)==limits[-1]
    inc=np.diff(t);inc[limits[1:-1]-1]=1
    print('time deltas',np.min(inc),np.max(inc),np.sum(inc==0),np.sum(inc!=1),flush=True)
    assert inc.min()>=1
    del inc
    order=np.argsort(t,kind='stable').astype('i4')
    tt=t[order]
    changes=np.r_[0,np.flatnonzero(np.diff(tt))+1,len(tt)]
    candidates=[]
    # 6335 km is below the minimum local WGS84 radius of curvature.
    # Extra 0.1 km and exact subsequent geodesic screening.
    for k,(i,j) in enumerate(zip(changes[:-1],changes[1:])):
        if j-i<2:continue
        a=order[i:j]
        lon=x[a]*(np.pi/180000);lat=y[a]*(np.pi/180000)
        c=np.cos(lat)
        points=np.column_stack([c*np.cos(lon),c*np.sin(lon),np.sin(lat)])
        hits=cKDTree(points).query_pairs(10.1/6335,output_type='ndarray')
        if len(hits):candidates.append(a[hits])
        if k%15000==0:print(k,'groups with pairs',len(candidates),flush=True)
    v=np.vstack(candidates)
    assert (v[:,0]<v[:,1]).all()
    a,b=v.T
    idx1=np.searchsorted(limits,a,side='right')-1
    idx2=np.searchsorted(limits,b,side='right')-1
    assert (idx1<idx2).all() and (t[a]==t[b]).all()
    dist=geodesic(x[a]*.001,y[a]*.001,x[b]*.001,y[b]*.001)
    q=pd.DataFrame(dict(first=idx1,second=idx2,i=a,j=b,slot=t[a],dist=dist))
    q=q[q.dist<=10].copy()
    q['age1']=q.slot-t[limits[idx1[q.index]]]
    q['age2']=q.slot-t[limits[idx2[q.index]]]
    q.to_pickle(CACHE/'pairs.pkl')
    print('all',len(q),'unique',len(q.groupby(['first','second'])),flush=True)
    print('close observations, both first day',len(q.query("age1<=4 and age2<=4 and dist<=1")))
if __name__=='__main__':groups()
