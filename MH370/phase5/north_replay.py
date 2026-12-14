"""Audit exit censorship. Extend the last 61 days to 7.6°N without changing release locations."""
from coastal_exact import *
from fields import load,spec
from scipy.ndimage import distance_transform_edt
import coasts
def ext_coast():
    tag=CACHE/'north'
    tag.mkdir(exist_ok=True)
    fname=tag/'coast-100-0.npz'
    if not fname.exists():
        old=coasts.N,coasts.CACHE
        try:
            coasts.N=9;coasts.CACHE=tag
            coasts.raster(100)
        finally:coasts.N,coasts.CACHE=old
    q=np.load(fname)
    return q['coast'],q['near']
def coarse_values(kind,a,q,b,top):
    # Retain the domain of the original regional experiment except the northern boundary.
    # Cut out identical values of full-domain fields and fill only the northward extension.
    # At most one extrapolated row/column can fall outside the domain in a half-step.
    nw=int(q[2]);ny=int(q[1]);stride=round(top[8]/q[8])
    start=int(774*q[4]);end=int(838*q[4])
    sub=a[start:end]
    nrow=int(np.ceil((7.6-q[5])*q[6]))+1
    out=np.empty((end-start,nrow,nw,a.shape[-1]),dtype=a.dtype)
    out[:,:ny]=sub
    y=q[5]+np.arange(ny-1,nrow)/q[6];x=q[7]+np.arange(nw)/q[8]
    ii=np.rint((x-top[7])*top[8]).astype(int)
    jj=np.rint((y-top[5])*top[6]).astype(int)
    assert np.diff(ii).min()==stride and np.diff(jj).min()==stride
    assert np.max(abs(top[5]+jj/top[6]-y))<2.e-5
    assert np.max(abs(top[7]+ii/top[8]-x))<2.e-5
    raw=np.load(CACHE/f'{kind}-extended.npz')
    values,dry,dt=spec[kind]
    extra=np.stack([raw[k] for k in values],axis=-1)
    v=extra[:,np.clip(jj,0,int(top[1])-1)[:,None],np.clip(ii,0,int(top[2])-1)[None,:]]
    # Outside the regional bounds, extrapolate east/west with nearest gridded values.
    hot=(v[0,:,:,0]==dry)
    assert np.all((v==dry)==hot[None,:,:,None])
    lookup=distance_transform_edt(hot,return_indices=True,return_distances=False)
    v[:,hot,:]=v[:,lookup[0][hot],lookup[1][hot],:]
    assert (v>-32000).all()
    use=(x>36.5)&(x<61.5)&~hot[0,:]
    assert np.array_equal(v[:,0,use],sub[int(q[4]):,-1,use])
    out[int(q[4]):,ny:]=v[:,1:]
    out[:int(q[4]),ny:]=v[:1,1:]
    new=q.copy();new[0]=len(out);new[1]=nrow;new[3]+=774
    return out,new
def extended(a,b,coast,near,ow=False):
    w=copy.copy(a if ow else b)
    assert np.array_equal(coast[:a.land.shape[0]],a.land)
    assert np.array_equal(near[:a.near.shape[0]-2],a.near[:-2])
    for k,key,field in [('current','water','w'),('wave','wave','a')]:
        g,q=load(k,'extended')
        if ow:g,q=coarse_values(k,getattr(a,key),getattr(a,field),g,q)
        else:
            old=getattr(b,key);oldq=getattr(b,field)
            assert np.allclose(oldq[2:],q[2:])
            assert np.array_equal(old[:,:-1],g[:,:old.shape[1]-1])
            # Guarantee exact original southern field including filled coast values.
            g=np.array(g);g[:,:old.shape[1]]=old
            q=oldq.copy();q[1]=g.shape[1]
        assert g.flags['C_CONTIGUOUS'] and g.dtype==np.int16
        setattr(w,key,g);setattr(w,field,q)
    w.land,w.near=coast,near
    w.extent=(36.,-22.,62.,7.6)
    w.start,w.end=775,838
    w.cfg=a.cfg.copy();w.cfg[:22]=np.r_[w.w,w.a,w.extent]
    w.cfg[23]=len(coast)
    return w
def engines():
    a=Engine('full',jobs=6);b=Engine('kojani',jobs=6)
    coast,near=ext_coast()
    return {'original':subset(a,b,0,0),'fine':b,'north_coarse':extended(a,b,coast,near,True),
            'north_fine':extended(a,b,coast,near)}
def run(count=None):
    site='kojani';e=engines()
    work=pd.read_csv(HOME/'flaps.csv')
    if count is not None:work=work.iloc[:count]
    data=[];t=time.time()
    for r in work.itertuples():
        raw=np.load(CACHE/'exact_kojani'/f'{r.model}_{r.south:.2f}.npz')['exact']
        for i in range(0,len(raw),15000):
            v=raw[i:i+15000]
            p=params(v[:,1],v[:,2],775+T0,r.model,K=300,key=v[:,0])
            cur={}
            for tag,g in e.items():
                z,h=g.positions(p,61,h=.25,stride=1,seed=r.seed+391,skip=775*4)
                flags=events(z,h,site)
                north=np.any(h[:,:,1]>-3.2,axis=0)
                fringe=0
                if tag.startswith('north'):
                    orig='fine' if tag=='north_fine' else 'original'
                    old,oldflag,prior=cur[orig]
                    # A deterministic midpoint can cross the edge even when the stochastic endpoint returns.
                    changed=(old[:,3]!=-4)&np.any(np.abs(z[:,:4]-old[:,:4])>1.e-8,axis=1)
                    fringe=int(changed.sum())
                    if fringe:
                        j,m=np.where(np.isfinite(prior[:-1,changed,0]))
                        xy=prior[:-1,changed][j,m]
                        sp=p[changed][m].copy()
                        sp[:,:2]=xy
                        sp[:,2]=775+T0+j*.25
                        vn=e[orig].velocity(sp)[:,1]
                        ym=sp[:,1]+.125*86400/111195*vn
                        highest=np.full(fringe,-90.)
                        np.maximum.at(highest,m,np.maximum(sp[:,1],ym))
                        assert np.min(highest)>-3.20001,(tag,fringe,highest.min())
                cur[tag]=(z,flags,h)
                row=dict(model=r.model,south=r.south,scenario=tag,n=len(v),exits=int((z[:,3]<0).sum()),
                         north_exit=int((z[:,3]==-4).sum()),crossed=int(north.sum()),fringe=fringe)
                for key in BASE:
                    orig='north_coarse' if tag=='north_fine' else 'original'
                    row[key]=flags[key].sum()
                    row['crossed_'+key]=(flags[key]&north).sum()
                    row['paired_'+key]=(flags[key]&cur[orig][1][key]).sum()
                    if tag.startswith('north'):
                        row['added_'+key]=(flags[key]&~oldflag[key]).sum()
                        row['removed_'+key]=(~flags[key]&oldflag[key]).sum()
                    else:
                        row['added_'+key]=row['removed_'+key]=0
                data.append(row)
        if (r.Index+1)%20==0:print(r.Index+1,round(time.time()-t,1),flush=True)
    s=pd.DataFrame(data).groupby(['model','south','scenario'],as_index=False).sum()
    q=s.groupby('scenario').sum(numeric_only=True)
    print(q[['n','north_exit','crossed','wet25_1','paired_wet25_1','crossed_wet25_1','wet25_7','land25_60','crossed_land25_60']].to_string())
    if len(work)==140:s.to_csv(HOME/'north_check.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
if __name__=='__main__':run()
