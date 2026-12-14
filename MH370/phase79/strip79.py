"""Unroll the SAS display across an arc-relative strip. Coordinates in km in local WGS84 AEQD."""
from pathlib import Path
import sys
P79=Path(__file__).resolve().parent;C79=P79/'.cache';C79.mkdir(exist_ok=True)
ROOT=P79.parent
sys.path[:0]=[str(ROOT/p) for p in ('phase6','phase78')]
from reverse import *
from pyproj import Transformer
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
import study as ga
import cv2
import rasterio as rio
CRS='+proj=aeqd +lon_0=94.6 +lat_0=-33.7 +datum=WGS84 +units=km'
proj=Transformer.from_crs(4326,CRS,always_xy=True).transform
inv=Transformer.from_crs(CRS,4326,always_xy=True).transform
def spline():
    t=pd.read_csv(ROOT/'phase10'/'arc_deltas.csv').query('32.2<=s<=35.5').iloc[::-1]
    e,n=proj(t.ga.values,-t.s.to_numpy())
    s=np.r_[0.,np.hypot(np.diff(e),np.diff(n)).cumsum()]
    # smooth tiny heading steps at the vertices, keep true locations for verification.
    p=CubicSpline(s,np.stack([e,n],axis=1))
    x,y=proj(94.454125,-33.873875)
    mid=minimize_scalar(lambda m:np.linalg.norm(p(m)-[x,y]),bounds=(0,s[-1]),method='bounded').x
    return CubicSpline(s-mid,np.stack([e,n],axis=1))
curve=spline()
def plane(s,c):
    v=curve(s);a=curve(s,1)
    n=a/np.linalg.norm(a,axis=-1,keepdims=True)
    return v[...,0]+n[...,1]*c,v[...,1]-n[...,0]*c
def sc(x,y):
    a,b=proj(np.asarray(x),np.asarray(y))
    q=np.stack([a,b],axis=-1)
    j=np.linspace(-202,210,413)
    s=j[cKDTree(curve(j)).query(q)[1]]
    for k in range(6):
        d=curve(s)-q;v=curve(s,1);dd=curve(s,2)
        s=s-np.sum(d*v,axis=-1)/np.sum(v*v+d*dd,axis=-1)
    a=curve(s,1);u=a/np.linalg.norm(a,axis=-1,keepdims=True)
    d=q-curve(s)
    return s,d[...,0]*u[...,1]-d[...,1]*u[...,0]
def sites():
    m=pd.read_csv(ROOT/'phase6'/'review_markers.csv').tail(16)[['id','kind','x','y']]
    h=pd.read_csv(ROOT/'phase78'/'marks.csv').query('level==60 & keep & tag<=14')
    g=h[['tag','x','y']].rename(columns={'tag':'id'}).assign(kind='mark')
    g.id=g.id.map(lambda i:f'F{i:02d}')
    q=pd.read_csv(ROOT/'phase6'/'voids_0_8.csv').query('y>=-35.2 & rad_m>24')[['id','x','y','km2','rad_m']].assign(kind='void')
    p=pd.concat([g,m,q],ignore_index=True)
    p['s'],p['c']=sc(p.x.to_numpy(),p.y.to_numpy())
    p.to_csv(P79/'sites.csv',index=False,float_format='%.8f')
    print(p[(p.kind!='void')|(p.id=='B0006')][['id','s','c']].round(3).to_string(index=False))
    return p
def lattice():
    s=np.arange(-7000,16000)*.005+.0025
    c=np.arange(-1300,2100)*.005+.0025
    return s,c
def read79():
    s,c=lattice()
    slab=np.empty((len(c),len(s)),'u1')
    with rio.open(ga.tif('Go')) as f:
        r=f.transform
        for i in range(0,len(s),600):
            cut=slice(i,i+600)
            e,n=plane(s[None,cut],c[:,None])
            x,y=inv(e,n)
            if i%4800==0:
                ss,cc=sc(x[:,0],y[:,0])
                print('column',i,abs(ss-s[i]).max(),abs(cc-c).max(),flush=True)
                assert abs(ss-s[i]).max()<1.e-6 and abs(cc-c).max()<1.e-6
            u=((x-r.c)/r.a).astype('i');v=((y-r.f)/r.e).astype('i')
            a,b=u.min(),v.min();arr=ga.readij(f,np.arange(a,u.max()+1),np.arange(b,v.max()+1))
            slab[:,cut]=arr[v-b,u-a]
    np.save(C79/'go.npy',slab)
    return slab
def image79():
    return np.load(C79/'go.npy',mmap_mode='r') if (C79/'go.npy').exists() else read79()
def plots():
    import matplotlib.pyplot as plt
    p=sites()
    z=image79();s,c=lattice()
    fig,axs=plt.subplots(3,1,figsize=(17,9))
    for ax,(l,r) in zip(axs,[(-34,-1),(-3,28),(27,60)]):
        seg=z[(c>=0)&(c<=10),:][:,(s>=l)&(s<=r)]
        print('pct',l,np.percentile(seg,[0,5,50,95,100]),flush=True)
        aa=cv2.resize(seg,(int(45*(r-l)),450),interpolation=cv2.INTER_AREA)
        ax.imshow(aa,extent=(l,r,0,10),vmin=0,vmax=180,cmap='gray',origin='lower',aspect='auto')
        for t in p.itertuples():
            if not (l<t.s<r and 0<t.c<10):continue
            col=('yellow' if t.kind=='mark' else ('cyan' if t.kind=='void' else 'lime'))
            ax.scatter(t.s,t.c,facecolor='none',edgecolor=col,s=165 if t.kind=='mark' else 30)
            if t.kind!='void':ax.text(t.s,t.c+.6,t.id,color=col)
        ax.axhline(5,color='white',ls=':',alpha=.45);ax.set_xlim(l,r);ax.set_ylim(0,10)
    fig.tight_layout();fig.savefig(C79/'strip.png',dpi=90);plt.close()
if __name__=='__main__':plots()
