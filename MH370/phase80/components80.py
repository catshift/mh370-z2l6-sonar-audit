"""Native uniform cores, visible by alternate sensor or unsupported. No inference about accepted swath quality."""
from flat80 import *
from scipy.ndimage import distance_transform_edt
from scipy.spatial import cKDTree
def runs(q):
    if not len(q):return np.empty((0,3),'i4'),np.array([],int),np.array([],int),np.array([],int)
    y,x=q[:,:2].T
    a=np.r_[0,np.flatnonzero((np.diff(y)!=0)|(np.diff(x)!=1))+1]
    b=np.r_[a[1:]-1,len(q)-1]
    z=np.c_[y[a],x[a],x[b]].astype('i4')
    p,n=ga.label(z,True)
    assert n==len(np.unique(p))
    ids=np.repeat(p,b-a+1)
    assert np.array_equal(q[a[ids],2],q[:,2])
    return z,a,b,ids
def geometry(key,q):
    with rio.open(ga.tif(key)) as f:
        tr=f.transform
        x=tr.c+(q[:,1]+.5)*tr.a;y=tr.f+(q[:,0]+.5)*tr.e
        mx,my=ga.scales(y)
        area=mx*my*abs(tr.a*tr.e)*1.e-6
    return tr,x,y,area
def other(key,x,y):
    z=np.zeros(len(x),'u1')
    with ga.ExitStack() as stack:
        for k,r in ga.mask_sources(stack).items():
            if k!=key:z|=ga.at(r,x,y)*ga.flag(k)
    return z
def describe_cores(key,q,filter_mode):
    t,x,y,area=geometry(key,q)
    r,a,b,lab=runs(q)
    if len(lab)==0:return pd.DataFrame(),{}
    km=np.bincount(lab,area)
    code=np.bincount(lab)
    cl=np.bincount(lab,area*(q[:,3]>=21))
    order=np.argsort(-km,kind='stable')
    order=order[code[order]>0]
    s=np.argsort(lab,kind='stable')
    lo=np.searchsorted(lab[s],order)
    hi=np.searchsorted(lab[s],order,side='right')
    rows=[]
    for i,k in enumerate(order):
        if km[k]<.00075:break
        ix=s[lo[i]:hi[i]]
        yy,xx=q[ix,:2].T
        west=xx.min();north=yy.min()
        z=np.zeros((1+np.ptp(yy),1+np.ptp(xx)),bool)
        z[yy-north,xx-west]=True
        mx,my=ga.scales(y[ix].mean())
        dx,dy=mx*t.a,-my*t.e
        d=distance_transform_edt(np.pad(z,1),sampling=(dy,dx))[1:-1,1:-1]
        off=np.unravel_index(d.argmax(),z.shape)
        jj=off[0]+north;ii=off[1]+west
        # geometric pixel centers vs. a disk entirely contained in the union of core rectangles
        rad=d[off]-.5*np.hypot(dx,dy)
        rows.append(dict(sensor=key,series=filter_mode,id=f'{key}-{i+1:04d}',code=k,value=int(q[ix[0],2]),
            count=code[k],km2=km[k],km2_21=cl[k],x=t.c+t.a*(ii+.5),y=t.f+t.e*(jj+.5),cx=x[ix].mean(),cy=y[ix].mean(),
            left=x[ix].min(),right=x[ix].max(),up=y[ix].max(),bottom=y[ix].min(),i=ii,j=jj,rad=rad,
            disk50=area[ix].mean()*np.sum(d-.5*np.hypot(dx,dy)>=50.),
            disk100=area[ix].mean()*np.sum(d-.5*np.hypot(dx,dy)>=100.)))
    v=pd.DataFrame(rows)
    stat=dict(sensor=key,series=filter_mode,cores=len(q),km2=area.sum(),islands=len(order),
              listed=len(v),listed_area=v.km2.sum() if len(v) else 0.,rad50=(v.rad>=50).sum() if len(v) else 0,
              rad100=(v.rad>=100).sum() if len(v) else 0)
    print(stat,flush=True)
    return v,stat
def check(key,q,alt):
    # Independent, literal validation of at least 1000 windows per sensor if available.
    rng=np.random.default_rng(7689)
    idx=rng.choice(len(q),size=min(1000,len(q)),replace=False)
    with rio.open(ga.tif(key)) as f:
        for i in idx:
            j,l,v,size=q[i]
            patch=f.read(1,window=Window(int(l-size//2),int(j-size//2),int(size),int(size)))
            assert patch.shape==(size,size) and (patch==v).all()
def run():
    rows=[];stats=[];over=[]
    for key in KEYS:
        q=read(key)
        _,x,y,a=geometry(key,q)
        alt=other(key,x,y)
        check(key,q,alt)
        np.savez_compressed(C80/('alt_'+key+'.npz'),alt=alt)
        for width in [5,9,21]:
            for code in np.unique(alt[q[:,3]>=width]):
                use=(q[:,3]>=width)&(alt==code)
                over.append(dict(sensor=key,width=width,code=code,also=ga.labels(code),n=use.sum(),area=a[use].sum()))
        for name,sel in [('full',q[:,3]>=9),('single',(q[:,3]>=9)&(alt==0))]:
            v,s=describe_cores(key,q[sel],name)
            if s:stats.append(s)
            rows.append(v)
    d=pd.concat(rows,ignore_index=True)
    d.to_csv(P80/'plates.csv.gz',index=False,float_format='%.10f',compression={'method':'gzip','mtime':0})
    pd.DataFrame(stats).to_csv(P80/'totals.csv',index=False,float_format='%.9f')
    pd.DataFrame(over).to_csv(P80/'overlap.csv',index=False,float_format='%.10f')
    print(d[d.series=='single'].nlargest(16,'rad')[['id','value','km2','x','y','rad']].round(5).to_string(index=False))
if __name__=='__main__':run()
