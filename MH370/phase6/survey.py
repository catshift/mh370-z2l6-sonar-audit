"""Screen the public mosaics with local and repeat contrast, comparing spatially shifted pairs."""
from footprint import *
from controls_test import disk
import hashlib,os,math,gzip,csv,time
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial import cKDTree
from functools import lru_cache
from collections import Counter
cv2.setNumThreads(1)
STEPS=(('0',0,0),('E',60,0),('W',-60,0),('N',0,-60),('S',0,60))
THRESHOLDS=[1.687952,2.,2.5,3.,3.85629,5.]
FLOOR=2.5
HALO=146
DEG=.02
def manage():
    global env,sources
    import atexit
    from multiprocessing.util import Finalize
    env=ExitStack()
    env.enter_context(rio.Env(GDAL_CACHEMAX=210000000))
    sources=opens(env)
    Finalize(None,env.close,exitpriority=2)
    atexit.register(env.close)
def targets(x,y,z):
    # Lattice cells are 0.0005 degrees. Work in 40 x 40 blocks with an extra sample ring.
    bits=np.zeros((NY//40,NX//40),np.uint8)
    for k in fixedkeys:
        # Check 50 m outside each block for sub-grid edges, then combine layer presence.
        ok=cv2.dilate((z&flag(k)).view('u1'),np.ones((3,3),'u1'))
        bits|=ok.reshape(NY//40,40,NX//40,40).max(axis=(1,3))
    return [(int(j),int(i),int(bits[j,i])) for j,i in np.argwhere(bits>0)]
@lru_cache(maxsize=512)
def disks(n,m):
    r=15
    # Equally spaced centers near 150 m apart. The outermost circles fit the tile.
    xs=np.arange(-(n-r)//30*30,n-r+1,30)
    ys=np.arange(-(m-r)//30*30,m-r+1,30)
    xs=xs[xs>=-(n-r)];ys=ys[ys>=-(m-r)]
    xx,yy=np.meshgrid(xs+n+HALO,ys+m+HALO)
    j,i=np.where(disk(r))
    return (yy.ravel()[:,None]+j[None,:]-r).astype('i4'),(xx.ravel()[:,None]+i[None,:]-r).astype('i4')
def samples(field,idx):
    q=field[idx]
    return np.where((q>-90).mean(axis=1)>=.70,q.max(axis=1),-100)
def counts(vals):
    return [int(np.count_nonzero(vals>-90))]+[int(np.count_nonzero(vals>=thr)) for thr in THRESHOLDS]
def combine(a,b,r):
    return np.where((a>-90)&(b>-90),np.minimum(a,r),-100.)
def peak_cands(v,frame,threshold=FLOOR,anchor=None):
    # A lower partner creates a flat plateau. Collapse ties *before* the per-block cap.
    local=(v==cv2.dilate(v,np.ones((31,31),'u1')))&(v>=threshold)
    j,i=np.where(local[frame])
    j+=HALO;i+=HALO
    if anchor is None:anchor=v
    best=np.lexsort((i,j,-anchor[j,i],-v[j,i]))
    if len(best)>1:
        taken=[]
        seen=np.zeros(len(best),bool)
        tree=cKDTree(np.column_stack((j,i)))
        for idx in best:
            if seen[idx]:continue
            taken.append(idx)
            seen[tree.query_ball_point((j[idx],i[idx]),r=15,p=np.inf)]=True
        best=np.array(taken)
    return np.column_stack((j[best],i[best]))
def matchpeak(maps,a,b,j,i):
    r=8
    val=maps[b][0][j-r:j+r+1,i-r:i+r+1]
    v=np.where(disk(r),val,-100)
    dy,dx=np.unravel_index(v.argmax(),v.shape)
    dy,dx=dy-r,dx-r
    return (dx*5,-dy*5,*[float(y[j,i]) for y in maps[a][:3]],*[float(y[j+dy,i+dx]) for y in maps[b][:3]])
def run_one(task):
    row,col,bits=task
    x=LEFT+(col+.5)*DEG;y=TOP-(row+.5)*DEG
    mx,my=scales(y)
    n=int(mx*.01/5);m=int(my*.01/5)
    ii=np.arange(-n-HALO,n+HALO+1)
    jj=np.arange(-m-HALO,m+HALO+1)
    xr=x+ii*5/mx;yr=y-jj*5/my
    frame=np.s_[HALO:-HALO,HALO:-HALO]
    idx=disks(n,m)
    plots=[];peaks=[];maps={};dilated={}
    for key,r in sources.items():
        if not bits&flag(key):continue
        q=readxy(r,xr,yr)
        if not usable(q[frame]).any():continue
        result=contrast(q,key)
        z=result[0]
        if z[frame].max()<-90:continue
        maps[key]=result
        values=samples(z,idx)
        v=z[frame]
        plots.append((row,col,key,'0',int(np.count_nonzero(v>-90)),float(v.max()),0,*counts(values)))
    for a,b in combinations(maps,2):
        name=a+'+'+b
        A=maps[a][0];B=maps[b][0]
        if b not in dilated:dilated[b]=cv2.dilate(B,disk(8))
        W=dilated[b]
        av=A[idx];bv=B[idx]
        repeated={}
        for tag,dx,dy in STEPS:
            if tag=='0':
                z=combine(A,B,W)
                points=z[idx]
                loc=peak_cands(z,frame,anchor=A)
                for rank,(j,i) in enumerate(loc):
                    peaks.append((row,col,name,xr[i],yr[j],float(z[j,i]),*matchpeak(maps,a,b,j,i),rank+1))
                valid=np.count_nonzero(z[frame]>-90);npeaks=len(loc);best=z[frame].max()
            else:
                where=idx[0]+dy,idx[1]+dx
                points=combine(av,B[where],W[where])
                valid=-1;npeaks=-1;best=points.max()
            vals=np.where((points>-90).mean(axis=1)>=.70,points.max(axis=1),-100)
            plots.append((row,col,name,tag,int(valid),float(best),int(npeaks),*counts(vals)))
            repeated[tag]=vals
        allok=np.logical_and.reduce([v>-90 for v in repeated.values()])
        for tag,z in repeated.items():
            vals=z[allok]
            plots.append((row,col,name,'common'+tag,-1,float(vals.max()) if len(vals) else -100,-1,*counts(vals)))
    return plots,peaks
def filehash():
    files=['survey.py','footprint.py','study.py','mosaics.py','controls_test.py','hashes.json']
    h=hashlib.sha256()
    for f in files:h.update((HOME/f).read_bytes())
    return h.hexdigest()[:12]
def batch(args):
    j,folder,tasks=args
    p=folder/f'{j:04d}.gz'
    if p.exists():return len(tasks)
    with gzip.open(p.with_suffix('.tmp'),'wt',encoding='ascii',newline='') as f:
        w=csv.writer(f)
        for task in tasks:
            a,b=run_one(task)
            w.writerows([('A',*v) for v in a])
            w.writerows([('B',*v) for v in b])
    p.with_suffix('.tmp').replace(p)
    return len(tasks)
kcounts=['n','gt1p69','gt2','gt2p5','gt3','gt3p86','gt5']
metrics=['row','col','key','shift','pixels','best','npeak',*kcounts]
pcols=['row','col','key','x','y','pair','east','north','a','pixel_a','count_a','b','pixel_b','count_b','within']
def combinefiles(folder,chunks):
    with gzip.open(CACHE/'metrics.csv.gz','wt',newline='') as f,gzip.open(CACHE/'pairs.csv.gz','wt',newline='') as p:
        a,b=csv.writer(f),csv.writer(p)
        a.writerow(metrics);b.writerow(pcols)
        for j in range(chunks):
            with gzip.open(folder/f'{j:04d}.gz','rt') as src:
                for i,*r in csv.reader(src):(a if i=='A' else b).writerow(r)
def run(workers=5):
    x,y,z=load()
    tasks=targets(x,y,z)
    del z
    print('zones',len(tasks),Counter(labels(q) for _,_,q in tasks),flush=True)
    folder=CACHE/filehash();folder.mkdir(exist_ok=True)
    chunks=[(j,folder,tasks[i:i+64]) for j,i in enumerate(range(0,len(tasks),64))]
    print(folder,len(chunks))
    t0=time.time()
    os.environ['OMP_NUM_THREADS']='1';os.environ['OPENBLAS_NUM_THREADS']='1'
    with ProcessPoolExecutor(workers,initializer=manage) as pool:
        n=0
        for i,k in enumerate(pool.map(batch,chunks)):
            n+=k
            if i%10==0:print(n,round(time.time()-t0,1),flush=True)
    assert n==len(tasks)
    combinefiles(folder,len(chunks))
def probe():
    manage()
    sites=[(89.38497495,-37.67200715),(88.98697081,-37.89138704),(95.18,-33.15),(94.8,-33.69)]
    for x,y in sites:
        j,i=int((TOP-y)/DEG),int((x-LEFT)/DEG)
        a,b=run_one((j,i,15))
        print('probe',x,y,[z for z in a if z[3]=='0'],b[:2])
    t0=time.perf_counter()
    for j in range(20):
        m,n=run_one((30+j,515-j,15))
    print('20 zones',time.perf_counter()-t0)
if __name__=='__main__':
    if 'probe' in sys.argv:probe()
    else:run(int(sys.argv[1]) if len(sys.argv)>1 else 5)
