"""Exploratory comparison to the strongest matched local control at each candidate."""
import survey as sv
from survey import *
from controls_test import neighbors
from multiprocessing.util import Finalize
from pathlib import Path
import atexit
XTRA=236
def begin():
    global env,r
    env=ExitStack()
    env.enter_context(rio.Env(GDAL_CACHEMAX=200000000))
    r=opens(env,['AUV','Tow'])
    Finalize(None,env.close,exitpriority=2)
    atexit.register(env.close)
def localstats(z,indices):
    # One 75 m disk per center, matched against up to 48 controls. Same masks as the controls test.
    i,j=indices
    allpts=z[j,i]
    best=allpts.max(axis=2)
    ok=(allpts>-90).sum(axis=2)>=.7*allpts.shape[2]
    ref=np.where(ok[:,1:],best[:,1:],-100)
    high=ref.max(axis=1)
    n=ok[:,1:].sum(axis=1)
    good=ok[:,0]&(n>=12)&(high>0)
    value=best[:,0]
    ratio=np.where(good,value/np.maximum(high,.001),np.nan)
    return value,high,n,ratio
def evaluate(A,B,frame,xr,yr,tag):
    # Field windows include 236 pixels on each side. The 300 m shift has separate padding.
    BB=cv2.dilate(B,disk(8))
    twin=combine(A,B,BB)
    valid=(twin>-90)
    passed=(twin>=1.35)&(np.maximum(A,BB)>=2.5)
    score=np.where(passed,A*BB,0)
    hot=(score==cv2.dilate(score,np.ones((31,31),'u1')))&passed
    j,i=np.where(hot[frame]);j+=XTRA;i+=XTRA
    area=valid[frame].sum()
    pos=np.argsort(-score[j,i],kind='stable')
    if len(pos)==0:return area,0,[]
    xs,ys=neighbors(75,0,False)
    xs=xs.astype('i4');ys=ys.astype('i4')
    rows=[]
    for start in range(0,len(pos),40):
        pick=pos[start:start+40]
        x=i[pick].astype('i4');y=j[pick].astype('i4')
        indices=(x[:,None,None]+xs,y[:,None,None]+ys)
        stats=[]
        for z in [A,B,twin]:stats.extend(localstats(z,indices))
        q=np.column_stack((xr[x],yr[y],A[y,x],BB[y,x],twin[y,x],*stats))
        rows.extend(q.tolist())
    return area,len(pos),rows
def task(row,col):
    x=LEFT+(col+.5)*DEG;y=TOP-(row+.5)*DEG
    mx,my=scales(y)
    n=int(mx*.01/5);m=int(my*.01/5)
    xi=n+XTRA;yi=m+XTRA
    xx=x+np.arange(-xi,xi+1)*5/mx;yy=y-np.arange(-yi,yi+1)*5/my
    a=contrast(readxy(r['AUV'],xx,yy),'AUV')[0]
    frame=np.s_[XTRA:-XTRA,XTRA:-XTRA]
    xx2=x+np.arange(-xi-60,xi+61)*5/mx;yy2=y-np.arange(-yi-60,yi+61)*5/my
    b=contrast(readxy(r['Tow'],xx2,yy2),'Tow')[0]
    k=1+(row*73+col*173)%4
    for tag,dx,dy in (STEPS[0],STEPS[k]):
        q=b[60+dy:60+dy+len(yy),60+dx:60+dx+len(xx)]
        area,peaks,records=evaluate(a,q,frame,xx,yy,tag)
        yield ['zone',row,col,tag,area,peaks]
        for rec in records:yield ['peak',row,col,tag,*rec]
def batch_local(args):
    j,out,work=args
    p=out/f'{j:04d}.gz'
    if not p.exists():
        with gzip.open(p.with_suffix('.tmp'),'wt',newline='') as f:
            w=csv.writer(f)
            for row,col in work:w.writerows(task(row,col))
        p.with_suffix('.tmp').replace(p)
    return len(work)
def collect(out,count):
    header=['row','col','which','x','y','a','b','pair']+[f'{k}_{s}' for k in ('auv','tow','duo') for s in ('peak','ref','n','ratio')]
    with gzip.open(CACHE/'local_all.csv.gz','wt',newline='') as u,open(CACHE/'local_blocks.csv','w',newline='') as f:
        z,p=csv.writer(f),csv.writer(u)
        z.writerow(['row','col','which','area','peaks']);p.writerow(header)
        for j in range(count):
            with gzip.open(out/f'{j:04d}.gz','rt') as src:
                for tag,*rec in csv.reader(src):
                    if tag=='zone':z.writerow(rec)
                    else:p.writerow(rec)
def run(workers=4):
    a=pd.read_csv(CACHE/'metrics.csv.gz')
    # Restrict the exploratory pass to tiles with unshifted overlap in the first screen.
    tasks=a.query('key=="AUV+Tow" and shift=="0" and pixels>0')[['row','col']].to_numpy().tolist()
    where=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()[:10]
    dest=CACHE/f'isolation_{where}';dest.mkdir(exist_ok=True)
    chunks=[(j,dest,tasks[i:i+24]) for j,i in enumerate(range(0,len(tasks),24))]
    print('eligible zones',len(tasks),dest,flush=True)
    os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
    t0=time.time()
    with ProcessPoolExecutor(workers,initializer=begin) as pool:
        n=0
        for j,num in enumerate(pool.map(batch_local,chunks)):
            n+=num
            if j%10==0:print('zones',n,round(time.time()-t0,2),flush=True)
    assert n==len(tasks)
    collect(dest,len(chunks))
def probe():
    begin()
    for x,y in [(89.38497495,-37.67200715),(88.98697081,-37.89138704),(92.4033,-35.2812)]:
        t0=time.time()
        j,i=int((TOP-y)/DEG),int((x-LEFT)/DEG)
        rows=list(task(j,i))
        print('pilot',x,y,'seconds',round(time.time()-t0,3),'zones',[r0 for r0 in rows if r0[0]=='zone'])
        a=np.array([s[4:] for s in rows if s[0]=='peak' and s[3]=='0'])
        if len(a):
            dx,dy=scales(y)
            d=np.hypot((a[:,0]-x)*dx,(a[:,1]-y)*dy)
            print('near',d.min(),a[d.argmin()].round(4))
if __name__=='__main__':
    if 'probe' in sys.argv:probe()
    else:run(int(sys.argv[1]) if len(sys.argv)>1 else 4)
