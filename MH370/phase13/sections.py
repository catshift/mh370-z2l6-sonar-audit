"""Sample the displayed backscatter grids on perpendiculars to the GA arc."""
from pairs import *
from rasterio.windows import Window
from scipy.ndimage import minimum_filter1d,gaussian_filter1d
import warnings
S=35.75+np.arange(5334)*.0003
R=np.arange(14*1852,32*1852,5.)
def look(m,x,y):
    t=m.transform
    j=np.floor((y-t.f)/t.e).astype(int)
    i=np.floor((x-t.c)/t.a).astype(int)
    ok=(j>=0)&(j<m.height)&(i>=0)&(i<m.width)
    out=np.zeros(i.shape,'uint8')
    if not ok.any():return out
    ii=i[ok];jj=j[ok]
    v=m.read(1,window=Window(int(ii.min()),int(jj.min()),int(np.ptp(ii)+1),int(np.ptp(jj)+1)))
    w=v[jj-jj.min(),ii-ii.min()]
    out[ok]=np.where(usable(w),w,0)
    return out
def section(S=S,R=R,names=('DHJ','Tow'),key='section'):
    f=CACHE/(key+'.npz')
    if f.is_file():
        with np.load(f) as a:
            assert np.array_equal(a['s'],S) and np.array_equal(a['r'],R)
            return {k:a[k] for k in names}
    z={k:np.zeros((len(S),len(R)),'uint8') for k in names}
    with gd.rio.Env(GDAL_CACHEMAX=700000000),ExitStack() as stack:
        src=opens(stack)
        for j in range(0,len(S),65):
            # Geodesic interpolation every 100 m, then linear on the 5 m grid.
            a=S[j:j+65];n=len(a)
            newR=np.arange(0,len(R)+20,20)
            xx,az=arc.normal(a)
            h=GEOD.fwd(*[np.ascontiguousarray(v) for v in np.broadcast_arrays(xx[:,None],-a[:,None],az[:,None],R[0]+newR*5.)])[:2]
            def expand(w):
                delta=(np.diff(w,axis=1)/20.)[:,:,None]*np.arange(20)[None,None,:]
                return (w[:,:-1,None]+delta).reshape(n,-1)[:,:len(R)]
            x,y=map(expand,h)
            if j==0:
                u=np.arange(0,len(R),7)
                sx,sy=GEOD.fwd(np.full(len(u),xx[1]),np.full(len(u),-a[1]),np.full(len(u),az[1]),R[u])[:2]
                assert np.max(abs(sx-x[1,u]))<1.e-8 and np.max(abs(sy-y[1,u]))<1.e-8
            for k in z:z[k][j:j+n]=look(src[k],x,y)
    np.savez(f,s=S,r=R,**z)
    return z
def profiles(q,keep,R=R):
    a=q[keep]
    # Only non-empty cells with at least 50 m of non-empty neighbours to each side.
    usable=minimum_filter1d(a,size=21,axis=1)>0.
    t=np.where(usable,a,np.nan).astype('f4')
    # Remove row-wise brightness shifts before averaging; report raw and local differences too.
    m=np.nanmean(t,axis=1);v=np.nanstd(t,axis=1)
    normalized=(t-m[:,None])/np.maximum(v[:,None],1.)
    grad=np.abs(np.diff(t,axis=1,prepend=np.nan))
    smooth=np.zeros_like(t)
    for j in range(0,len(t),150):
        b=t[j:j+150];g=grad[j:j+150]
        def filt(v):return gaussian_filter1d(v,sigma=20,axis=1,truncate=3.)
        smooth[j:j+len(b)]=b-filt(np.nan_to_num(b))/np.maximum(.05,filt(np.isfinite(b).astype('f4')))
    out=pd.DataFrame({'metres':R,'nm':R/1852.,'coverage':(a>0).mean(0),
        'n':usable.sum(0),'resid':np.nanmean(smooth,axis=0),'level':np.nanmean(t,axis=0),
        'contrast':np.nanmean(normalized,axis=0),'grad':np.nanmean(grad,axis=0)})
    return out
def run():
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        z=section()
        q=pd.read_csv(ROOT/'pairs.csv').query("pair_source=='DHJ'")
        allowed=(abs(S[:,None]-q.s.values[None,:])>.009).all(1)
        print('excluded',len(S)-allowed.sum(),flush=True)
        rows=[]
        for k,a in z.items():
            for name,keep in [('all',allowed),('north',allowed&(S<=36.55)),('south',allowed&(S>36.55))]:
                p=profiles(a,keep)
                p['source']=k;p['part']=name
                rows.append(p)
                print(k,name,p.n.max(),p.coverage.max(),flush=True)
        pd.concat(rows).to_csv(ROOT/'profiles.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':run()
