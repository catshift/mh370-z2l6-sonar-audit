"""Tow pixels held fixed, compare observed and shifted AUV residual darkness on identical support."""
from rank import *
D=[0,20,60,100]
vec=[(0,0)]+[(dx*r,dy*r) for r in D[1:] for dx,dy in [(1,0),(0,-1),(-1,0),(0,1)]]
def jitter():
    z=grid()
    x,y=lattice(5)
    offset=np.arange(-100,len(x)+100)*5+2.5-100000
    px=XC+offset/E;py=YC-offset/N
    out=np.zeros((50,50,4,2,len(vec)+1),dtype='int64')
    # strata <2, 2-10, 10+, unknown. 4km blocks. box and control.
    group=np.select([z['slope_native']<2,z['slope_native']<10,z['slope_native']>=10],[0,1,2],3)
    j0,i0=np.indices(z['valid'].shape,sparse=True)
    strata=((j0//40*50+i0//40)*4+group)*2+z['box']
    r=out.reshape(-1,out.shape[-1])
    start=time.time()
    with rio.Env(GDAL_CACHEMAX=640*1024**2),ExitStack() as stack:
        tow,auv=[stack.enter_context(rio.open(data.tif(k))) for k in ('Tow','AUV')]
        for i in range(0,len(y),800):
            if not z['AUV_n'][i//20:i//20+40].any():continue
            q=read_strip(tow,x,y[i:i+800])
            w=read_strip(auv,px,py[i:i+1000])
            a,b=np.where((q>=230)&(w[100:-100,100:-100]!=0))
            if not len(a):continue
            ix=(a+100)*w.shape[1]+b+100
            valid=np.ones(ix.shape,'?')
            for dx,dy in vec[1:]:
                valid&=w.ravel()[ix+dx+dy*w.shape[1]]!=0
            ix=ix[valid]
            strata_v=strata[(a[valid]+i)//20,b[valid]//20]
            r[:,0]+=np.bincount(strata_v,minlength=len(r))
            for k,(dx,dy) in enumerate(vec):
                ok=w.ravel()[ix+dx+dy*w.shape[1]]>=240
                r[:,k+1]+=np.bincount(strata_v[ok],minlength=len(r))
            if not i%4000:print(i,len(ix),round(time.time()-start,1),flush=True)
    assert out[...,0].sum()<=z['tow_low_multi'].sum()
    u,v,w,t=np.indices(out.shape[:-1])
    a=pd.DataFrame(dict(row=u.ravel(),col=v.ravel(),slope=w.ravel(),box=t.ravel(),n=r[:,0],**{'n'+str(k):r[:,k+1] for k in range(len(vec))}))
    a[a.n>0].to_csv(OUT/'jitter_blocks.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    return a
def summarize(a):
    rows=[];rng=np.random.default_rng(63082)
    for group,mask in [('box',a.box==1),('outside',a.box==0)]:
        for s in [-1,0,1,2]:
            q=a[mask&((a.slope==s)|(s<0))&(a.n>0)].groupby(['row','col']).sum()
            vv=q[['n'+str(j) for j in range(len(vec))]].to_numpy()
            b=q.n.to_numpy()
            if not len(q):continue
            boot=rng.integers(0,len(q),size=(1500,len(q)))
            denom=b[boot].sum(1)
            sums=100*vv.sum(0)/b.sum()
            for j,d in enumerate(D[1:]):
                sl=slice(1+4*j,5+4*j)
                delta=100*(vv[:,0]-vv[:,sl].mean(1))
                qs=np.percentile(delta[boot].sum(1)/denom,[2.5,50,97.5])
                n,e,so,we=sums[sl]
                rows.append(dict(region=group,terrain=s,distance=d*5,n=b.sum(),blocks=len(q),both=sums[0],east=n,north=e,west=so,south=we,
                         shifted=sums[sl].mean(),extra=delta.sum()/b.sum(),q025=qs[0],q50=qs[1],q975=qs[2]))
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'jitter.csv',float_format='%.7f',index=False)
    print(d[(d.terrain==-1)|(d.distance==500)].round(3).to_string(index=False))
if __name__=='__main__':
    summarize(pd.read_csv(OUT/'jitter_blocks.csv.gz') if 'offline' in sys.argv else jitter())
