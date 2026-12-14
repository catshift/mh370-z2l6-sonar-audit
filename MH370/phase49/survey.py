"""Scan a 200 km square at 5 m and aggregate to 100 m. Each layer remains distinct."""
from terrain import *
from native import library,ptr
import ctypes as ct
LABEL=['Tow','AUV','DHJ']
NAMES=[k+'_'+v for k in LABEL for v in ['n','lo32','lo64','lo','hi']]+['valid','multi','triple','all32','all64','dark',
    'anydark','any32','any64','bright','tow_low_multi','tow_low_other','multi_dark']
assert len(NAMES)==28
@lru_cache()
def engine():
    lib=library(HERE/'pixels.cpp',True)
    lib.hist.argtypes=[ct.c_int]*2+[ct.c_void_p]*5;lib.hist.restype=None
    lib.metrics.argtypes=lib.hist.argtypes;lib.metrics.restype=None
    return lib
def run_batch(blocks,cut=None,mask=None):
    nr,nc=blocks[0].shape
    assert nr%20==0 and nc%20==0
    assert [b.dtype.name for b in blocks]==['uint8','uint8','uint16']
    assert all(z.shape==(nr,nc) for z in blocks)
    args=(nr//20,nc//20,*[ptr(b) for b in blocks])
    if cut is None:
        assert mask.shape==(nr//20,nc//20) and mask.dtype==np.uint8
        out=np.zeros((3,2,256),'uint64')
        engine().hist(*args,ptr(mask),ptr(out))
    else:
        assert cut.dtype==np.int32 and cut.shape==(3,)
        out=np.empty((nr//20,nc//20,len(NAMES)),np.uint16)
        engine().metrics(*args,ptr(cut),ptr(out))
    return out
def read_strip(f,x,y):
    if f.bounds.left>=x[-1] or f.bounds.top<=y[-1] or f.bounds.right<=x[0] or f.bounds.bottom>=y[0]:
        return np.zeros((len(y),len(x)),f.dtypes[0])
    return np.ascontiguousarray(data.readxy(f,x,y))
def test():
    rg=np.random.default_rng(58013)
    q=[rg.integers(0,lim,size=(120,240),dtype=typ) for lim,typ in [(256,'u1'),(256,'u1'),(257,'u2')]]
    for b in q:b[rg.uniform(size=b.shape)<.45]=0
    mask=rg.integers(0,2,(6,12),dtype='u1')
    h=run_batch(q,mask=mask)
    cut=np.array([16,26,34],'i4')
    v=run_batch(q,cut)
    e=np.stack([np.where((b>0)&(b<256),255-b.astype('i') if j<2 else b.astype('i'),-1) for j,b in enumerate(q)])
    use=np.repeat(np.repeat(mask,20,axis=0),20,axis=1).astype(bool)
    for k in range(3):
        assert np.array_equal(h[k,1],np.bincount(e[k][use&(e[k]>=0)],minlength=256))
    ok=e>=0
    lo=(e<=cut[:,None,None])&ok
    def count(B):return B.reshape(6,20,12,20).sum((1,3))
    d=(lo.sum(0)==ok.sum(0))&ok.any(0)
    for name,pix in [('dark',d),('anydark',lo.any(0)),('multi',ok.sum(0)>=2),('all32',(e.max(0)<=32)&ok.any(0)),('tow_low_other',lo[0]&~d)]:
        assert np.array_equal(v[:,:,NAMES.index(name)],count(pix))
    print('synthetic OK',flush=True)
def run():
    start=time.time()
    x,y=lattice(5)
    m=(terrain()['slope_native']<2).astype('u1')
    nr,nc=m.shape
    count=np.zeros((3,2,256),dtype=np.uint64)
    W=50
    target=np.empty((nr,nc,len(NAMES)),'uint16')
    with rio.Env(GDAL_CACHEMAX=640*1024**2),ExitStack() as stack:
        handles={k:stack.enter_context(rio.open(data.tif(k))) for k in LABEL+['Go']}
        assert handles['Go'].bounds.left>max(x)
        for mode in ['hist','survey']:
            for i in range(0,nr,W):
                yy=y[i*20:(i+W)*20]
                blocks=[read_strip(handles[k],x,yy) for k in LABEL]
                if mode=='hist':count+=run_batch(blocks,mask=m[i:i+W])
                else:target[i:i+W]=run_batch(blocks,cut=cut)
                if i%250==0:print(mode,i,round(time.time()-start,1),flush=True)
                del blocks
            if mode=='hist':
                cut=np.array([np.searchsorted(np.cumsum(k),k.sum()*.0367) for k in count[:,1]],'i4')
                assert np.all(count[:,1].sum(axis=1)>0)
                print('cuts',cut,'totals',count.sum(axis=2),flush=True)
                rows=[dict(layer=k,flat=fl,echo=i,n=v,low=bool(i<=cut[n])) for n,k in enumerate(LABEL) for fl in [0,1] for i,v in enumerate(count[n,fl])]
                pd.DataFrame(rows).to_csv(HERE/'counts.csv',index=False)
    for j,k in enumerate(LABEL):assert target[:,:,5*j].sum()==count[j,0].sum()
    assert np.all(target.max(axis=(0,1))<=400)
    np.savez_compressed(CACHE/'survey.npz',names=NAMES,v=target)
    print('all',target[:,:,15].sum(),'elapsed',time.time()-start,flush=True)
if __name__=='__main__':
    test()
    if 'test' not in sys.argv:run()
