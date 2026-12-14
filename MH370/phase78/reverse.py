"""Reverse prediction: take *all* candidate marks on ATSB fig. 73, then measure detection against held-out voids."""
from pathlib import Path
import sys
P78=Path(__file__).resolve().parent
sys.path.insert(0,str(P78.parent/'phase77'))
from palette import *
from scipy.ndimage import find_objects
from scipy.spatial import cKDTree
@lru_cache()
def extent():
    with np.load(ROOT/'phase33'/'.cache'/'common.npz') as f:a=f['frac']
    y,x=np.where(a>0)
    ux,vy=uv(85.505+.01*x,-32.005-.01*y)
    return cKDTree(np.c_[ux,vy])
@lru_cache()
def control():
    q=points77()
    return q,q[q.group.isin(['inspected','other39'])].copy().reset_index(drop=True)
def blobs(t):
    plane=frames()['purple']
    lab,n=label(plane>t,structure=np.ones((3,3)))
    rows=[]
    for k,(a,b) in enumerate(find_objects(lab),1):
        m=lab[a,b]==k
        h,w=m.shape
        p=plane[a,b]*m
        j,i=np.unravel_index(p.argmax(),m.shape)
        u,v=i+b.start,j+a.start
        y,x=np.where(m);wt=p[m]
        c=b.start+np.average(x,weights=wt);d=a.start+np.average(y,weights=wt)
        rv,gv,bv=pic()[v,u]
        rows.append(dict(level=t,tag=k,u=u,v=v,uc=c,vc=d,n=m.sum(),width=w,height=h,
            score=p.max(),r=rv,g=gv,b=bv,angle=np.rad2deg(np.arctan2(bv-gv,rv-gv))))
    z=pd.DataFrame(rows)
    if len(z)==0:return z
    z['x'],z['y']=ll(z.uc.to_numpy(),z.vc.to_numpy())
    z['product']=extent().query(z[['uc','vc']].values)[0]
    # broad violet outline on the southwest side and unconnected fragments are excluded by length/area
    z['keep']=(z['product']<=1.5)&(z.n<=180)&(z.width<=28)&(z.height<=28)
    q,orig=control()
    for name,v in [('all',q),('original',orig),('smaller',q[q.rad_m<95]),('above50',q[q.rad_m>=50]),('big',q[q.km2>=.1])]:
        for suffix,x,y in [('',v.u,v.v),('_c',*uv(v.cx,v.cy))]:
            dist,near=cKDTree(np.c_[x,y]).query(z[['uc','vc']].values)
            z['id_'+name+suffix]=v.id.to_numpy()[near]
            z['dist_'+name+suffix]=dist
            if name=='all' and not suffix:z['km2']=v.km2.to_numpy()[near];z['rad_m']=v.rad_m.to_numpy()[near]
    z['novel']=z.dist_original>3.
    return z
def neighbors(p,sel,dx,dy):
    return cKDTree(p[['u','v']]).query(np.stack([sel.uc.to_numpy()[:,None]+dx,sel.vc.to_numpy()[:,None]+dy],axis=-1))[0]
def run():
    a=pd.concat([blobs(t) for t in [40,60,80,100]],ignore_index=True)
    z=a[(a.level==60)&a.keep]
    print('markers by threshold',a[a.keep].groupby('level').novel.agg(['size','sum']))
    print(z[['tag','x','y','n','score','angle','id_all','dist_all','km2','rad_m','dist_original','novel']].round(3).to_string(index=False)[:2860])
    a.to_csv(P78/'marks.csv',index=False,float_format='%.8f')
    q,orig=control()
    rows=[];lags=[]
    for (level,novel),v in [( (t,g),z[z.novel] if g else z ) for t,z in a[a.keep].groupby('level') for g in [False,True]]:
        if not len(v):continue
        # Common integer displacement respecting visibility and the 3 pixel exclusion wherever applicable
        u,vv=v.uc.to_numpy()[:,None],v.vc.to_numpy()[:,None]
        dx,dy=offsets(4,12)
        xy=np.stack([u+dx,vv+dy],axis=2)
        ok=extent().query(xy)[0]<=1.5
        if novel:ok&=cKDTree(orig[['u','v']]).query(xy)[0]>3.
        for family,mask in [('all',q.km2>0),('large',q.km2>=.05),('radius',q.rad_m>=50)]:
            pick=q[mask]
            graph=cKDTree(pick[['u','v']])
            loc=graph.query(v[['uc','vc']])[0]
            d=graph.query(xy)[0]
            for r in (1.,1.5,2.,3.):
                ref=np.sum(ok&(d<=r),axis=1)/np.maximum(ok.sum(axis=1),1)
                hit=loc<=r
                # ensure matched controls for every retained target
                use=ok.sum(axis=1)>100
                lags.append(pd.DataFrame(dict(level=level,novel=novel,family=family,radius=r,
                     n=ok[use].sum(axis=0),hits=((d[use]<=r)&ok[use]).sum(axis=0),dx=dx,dy=dy)))
                rows.append(dict(level=level,novel=novel,family=family,radius=r,marks=len(v),count=hit.sum(),
                    matched=use.sum(),n=hit[use].sum(),frac=hit[use].mean() if use.any() else np.nan,
                    shifted=ref[use].mean() if use.any() else np.nan,nearest=np.median(loc)))
    t=pd.DataFrame(rows)
    t.to_csv(P78/'reverse.csv',index=False,float_format='%.7f')
    pd.concat(lags).to_csv(P78/'shifts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(t.query('level==60 & radius in [1.5,2]').round(3).to_string(index=False))
if __name__=='__main__':run()
