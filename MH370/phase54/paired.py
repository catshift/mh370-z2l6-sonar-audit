"""Dense colocated five-metre sampling. Geometric tests under stipulated nominal cross-track settings."""
from control import *
H=[100,125,150,200]
Z=[0,2,5,10]
C54=ROOT54/'.cache';C54.mkdir(exist_ok=True)
def targets():
    ids=['R01','R02','R03','R04','R05','R06','R07','R08','R09','R10','R12','R13','R14','R17','R19',
         'T1','T2','T3','T4','D01','D02','D03','C5']
    r=dict((tag,(x,y)) for tag,x,y in sites())
    for tag in ids:yield tag,*r[tag]
@lru_cache()
def lib():
    f=library(ROOT54/'profile54.cpp',True).inspect
    f.argtypes=[ct.c_int]*3+[ct.c_void_p]*6;f.restype=None
    return f
def project(z,ix,iy,dx,dy):
    assert min(ix)>80*max(abs(dx)) and max(ix)+80*max(abs(dx))+1<z.shape[1]
    assert min(iy)>80*max(abs(dy)) and max(iy)+80*max(abs(dy))+1<z.shape[0]
    args=[np.ascontiguousarray(a,t) for a,t in zip([z,ix,iy,dx,dy],['f','d','d','d','d'])]
    out=np.full((2,9,4,len(iy),len(ix)),255,'u1')
    lib()(len(iy),len(ix),z.shape[1],*[ptr(t) for t in args],ptr(out))
    assert np.all((out==255)|(out<=4))
    return out
def test():
    z=np.zeros((40,250),'f')
    a=np.array([125.]);b=np.arange(10.,16.)
    d=np.ones_like(b)
    assert not project(z,a,b,d,d*0).any()
    z[:,135]=16 # at 125 m, equivalent 128 m at 1 km for a point on the bed
    t=project(z,a,b,d,d*0)
    assert (t[0,-1,:,0].ravel()==[2,1,0,0]).all() and not t[1].any()
    z[:,75]=np.nan
    w=project(z,a,b,d,d*0)
    assert not w[1,0].any() and (w[1,-1]==255).all() and (w[0]==t[0]).all()
    print('profile tests passed',flush=True)
def profile(x,y,key,R=1000.):
    e,n=data.scales(y)
    d=np.arange(-R+2.5,R,5)
    xx=x+d/e;yy=y-d/n
    if key=='ga':
        u,v=relative(xx,yy)
        with rio.open(DEPTH) as f:z,ix,iy=windowed(f,xx,yy,25)
        ew=150*u;sn=150*v
    else:
        tag='g'+str(int(x>=88.30))+str(int(y>=-38))
        gx,gy,z=alt_tile(tag)
        ix,iy,ew,sn=metric(xx,yy,gx,gy)
        # The D02 disk is near a quadrant boundary. Never extrapolate past the tile.
        if min(ix.min(),iy.min(),z.shape[0]-iy.max(),z.shape[1]-ix.max())<26:
            z=np.pad(z,30,constant_values=np.nan)
            ix+=30;iy+=30
    def ray(course):
        alpha=np.deg2rad(course+90)
        return project(z,ix,iy,12.5*np.sin(alpha)/ew,-12.5*np.cos(alpha)/sn)
    return ray
def view(x,y,R=1000):
    v=fresh(x,y,R)
    echoes=np.stack([v[k] for k in LABEL])
    valid=np.isfinite(echoes)
    single=valid.sum(0)==1
    dark=valid.any(0)&(((echoes<=[[[25]],[[15]],[[25]]])|~valid).all(0))
    e,n=data.scales(y)
    a=np.arange(-R+2.5,R,5)
    lon,lat=np.meshgrid(x+a/e,y-a/n)
    dist=G.inv(np.full_like(lon,x),np.full_like(lon,y),lon,lat)[2]
    disk=dist<=1000
    return disk,single,dark,v
def pairs(width):
    return [(r//50-12,(width-r)//50-12) for r in range(width-1000,1001,50)]
def measure(tag,x,y,course,f1,f2,disk,sg,dark):
    t1=f1.reshape(2,9,4,-1);t2=f2.reshape(2,9,4,-1)
    # Complete throughout the overlap scenarios if both end rays at 1000 m are good.
    common=np.maximum(t1,t2)<255
    ray=np.minimum(t1,t2)
    low=disk&sg&dark
    total=low.sum()
    assert total>0 or tag=='C5'
    for width in [1600,1700,1800,2000]:
        pp=pairs(width)
        ia,ib=list(zip(*pp))
        A=ray[0,np.asarray(ia)];B=ray[1,np.asarray(ib)]
        good=(common[0,np.asarray(ia),0]&common[1,np.asarray(ib),0])
        ok=good.all(0)&disk.ravel()
        fixed=ok&low.ravel()
        joint=np.minimum(A,B)
        lo=joint.min(0);hi=joint.max(0)
        ij=(len(pp)-1)//2
        count=int(fixed.sum())
        for iz,obj in enumerate(Z):
            sizes=[]
            for h,alt in enumerate(H):
                yes=lo[iz]>h
                med=joint[ij,iz]>h
                hits=(joint[:,iz]>h)&fixed
                all_area=25.e-6*(yes&fixed).sum()
                row=dict(tag=tag,x=x,y=y,course=course,width=width,object_m=obj,alt=alt,samples=len(pp),
                     km=disk.sum()*25e-6,single=(sg&disk).sum()*25e-6,weak=total*25e-6,known=ok.sum()*25e-6,low_known=count*25e-6,
                     first=hits[0].sum()*25e-6,last=hits[-1].sum()*25e-6,center=(med&fixed).sum()*25e-6,
                     every=all_area,avg=hits.sum()/len(pp)*25e-6,any=((hi[iz]>h)&fixed).sum()*25e-6,
                     geom=(yes&ok).sum()*25e-6,geom_single=(yes&ok&sg.ravel()).sum()*25e-6)
                sizes.append(all_area)
                if width==1700 and course==53 and obj in (0,2) and alt in (100,125):
                    np.savez_compressed(C54/f'{tag}_{obj}_{alt}.npz',ok=ok.reshape(disk.shape),yes=yes.reshape(disk.shape)&ok.reshape(disk.shape),disk=disk,single=sg,dark=dark)
                yield row
            assert max(np.diff(sizes))<=1e-9
def evaluate():
    test()
    out=[];start=time.time()
    for tag,x,y in targets():
        disk,sg,dark,v=view(x,y)
        u=profile(x,y,'ga');p=profile(x,y,'gmrt')
        for c in (53,30,45,60):
            out.extend(measure(tag,x,y,c,u(c),p(c),disk,sg,dark))
        if tag in ['R01','R07','R14','T2','D03']:print(tag,round(time.time()-start,2),flush=True)
    a=pd.DataFrame(out)
    a.to_csv(ROOT54/'sweep.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    q=a.query('course==53 and width==1700 and alt==125 and object_m==2')
    print(q[['tag','weak','low_known','first','center','last','every','avg','any','geom']].round(4).to_string(index=False))
if __name__=='__main__':evaluate()
