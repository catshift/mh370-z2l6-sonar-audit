"""Search for constant, *nonzero* square neighbourhoods on original grids, irrespective of the value."""
from pathlib import Path
import sys,time
P80=Path(__file__).resolve().parent;C80=P80/'.cache';C80.mkdir(exist_ok=True)
ROOT=P80.parent
sys.path.insert(0,str(ROOT/'phase6'))
import dense as ga
import rasterio as rio,numpy as np,pandas as pd,cv2
from rasterio.windows import Window
from numpy.lib.stride_tricks import sliding_window_view
KEYS=['Go','DHJ','AUV','Tow']
def calc(z):
    # A center is valid iff min=max in the full box and that value is visible in this product.
    sq=np.ones((5,5),'u1')
    eq=(cv2.erode(z,sq)==cv2.dilate(z,sq))&ga.usable(z)
    big=cv2.erode(eq.astype('u1'),sq)
    huge=cv2.erode(big,np.ones((13,13),'u1'))
    return eq,big,huge
def verify():
    rng=np.random.default_rng(1758)
    for t in ['u1','u2']:
        z=rng.integers(0,256,size=(197,252),dtype=t)
        for v in [0,2,253,255,243,10,133,256 if t=='u2' else 5]:
            j=rng.integers(123);i=rng.integers(210);z[j:j+65,i:i+30]=v
        for got,h in zip(calc(z),[2,4,10]):
            a=sliding_window_view(z,(2*h+1,2*h+1))
            q=(a.min(axis=(2,3))==a.max(axis=(2,3)))&ga.usable(z[h:-h,h:-h])
            assert np.array_equal(got[h:-h,h:-h],q)
    print('197/252 arrays verified',flush=True)
def compute(key):
    support=np.load(ROOT/'phase6'/('blocks_'+key+'.npz'))['support']
    n=0;pieces=[];start=time.time()
    with rio.Env(GDAL_CACHEMAX=420000000),rio.open(ga.tif(key)) as f:
        assert f.block_shapes==[(512,512)]
        for count,(j,i) in enumerate(np.argwhere(support>0)):
            l=i*512;t=j*512
            right=min(f.width,l+512);bottom=min(f.height,t+512)
            left=max(l-10,0);top=max(t-10,0)
            x1=min(f.width,right+10);y1=min(f.height,bottom+10)
            a=f.read(1,window=Window(int(left),int(top),int(x1-left),int(y1-top)))
            if left!=l-10 or top!=t-10 or x1!=right+10 or y1!=bottom+10:
                a=np.pad(a,((top+10-t,bottom+10-y1),(left+10-l,right+10-x1)))
            c=a[10:-10,10:-10]
            assert c.shape==(bottom-t,right-l)
            m=ga.usable(c).sum()
            assert m==support[j,i]
            n+=int(m)
            five,nine,large=calc(a)
            y,x=np.nonzero(five[10:-10,10:-10])
            if len(y):
                size=5+4*nine[10+y,10+x]+12*large[10+y,10+x]
                pieces.append(np.column_stack([t+y,l+x,c[y,x],size]).astype('i4'))
            if count and count%4000==0:
                print(key,count,len(pieces),sum(map(len,pieces)),round(time.time()-start,2),flush=True)
        assert n==support.sum()
    a=np.vstack(pieces) if pieces else np.empty((0,4),'i4')
    a=a[np.lexsort((a[:,1],a[:,0]))]
    f=C80/(key+'.npz')
    np.savez_compressed(f,samples=a)
    print(key,'n',n,'equal',len(a),'secs',round(time.time()-start,2),flush=True)
    return a
def read(key):
    path=C80/(key+'.npz')
    return np.load(path)['samples'] if path.exists() else compute(key)
def describe(key,redo=False):
    q=read(key) if not redo else compute(key)
    with rio.open(ga.tif(key)) as f:
        t=f.transform
        y=t.f+t.e*(np.arange(f.height)+.5)
        mx,my=ga.scales(y)
        areas=mx*my*abs(t.a*t.e)*1.e-6
    hist=np.load(ROOT/'phase6'/('blocks_'+key+'.npz'))['hist']
    rows=[]
    for k in [5,9,21]:
        b=q[q[:,3]>=k]
        w=areas[b[:,0]];counts=np.bincount(b[:,2],minlength=257);km=np.bincount(b[:,2],weights=w,minlength=257)
        for code in np.flatnonzero(counts):
            rows.append(dict(sensor=key,width=k,value=code,count=counts[code],km2=km[code],total=hist[code],share=counts[code]/hist[code]))
        print(key,k,len(b),round(w.sum(),5),[(int(n),round(float(km[n]),5)) for n in np.argsort(-km)[:5]],flush=True)
    t=pd.DataFrame(rows,columns=['sensor','width','value','count','km2','total','share'])
    t.to_csv(P80/('cores_'+key+'.csv'),index=False,float_format='%.10f')
if __name__=='__main__':
    verify()
    for key in (sys.argv[1:] or KEYS):describe(key)
