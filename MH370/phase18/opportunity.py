"""Empirical hit fractions for a pre-specified family of open sea disks.
Use all valid cells for raw brightness, no independence assumption among centers.
"""
from scene import *
RADS=[2,5,10,22,50]
def masks(d,sel,ii,jj):
    xs,ys=d['x'][jj],d['y'][ii]
    loc=(abs(xs-X)<=3)&(abs(ys-Y)<=3)
    same=abs(d['sample'][ii,jj].astype('i')-1311)<=100
    clear=d['good'][ii,jj]
    return dict(orbit=sel,local=sel&loc,sample=sel&same,local_sample=sel&loc&same,
                local_clear=sel&loc&clear,sample_clear=sel&same&clear,local_sample_clear=sel&loc&same&clear)
def area_counts(d,p,r,t):
    rows=[]
    i=0
    ar=areas(d['y'],d['trans'].a,d['trans'].e)
    # 8-connected cells, count a component once by its brightest on-mask cell in each region.
    cn,labels,stats,means=cv2.connectedComponentsWithStats(r.astype('u1'),connectivity=8)
    a,b=np.where(r)
    order=np.argsort(-d['rad'][a,b],kind='stable')
    a=a[order]; b=b[order]
    groups=masks(d,np.ones(len(a),bool),a,b)
    for key,cond in groups.items():
        i=key
        idx=np.flatnonzero(cond)
        first=idx[np.unique(labels[a[idx],b[idx]],return_index=True)[1]]
        x,y=b[first],a[first]
        total,n=0,0
        for j in range(0,len(p),512):
            g=np.s_[j:j+512,:]
            ii,jj=np.ogrid[j:min(j+512,len(p)),0:p.shape[1]]
            nz=masks(d,p[g],ii,jj)[key].sum(axis=1)
            n+=nz.sum();total+=nz@ar[g[0]]
        rows.append(dict(zone=key,valid_cells=n,area_km2=total,bright_cells=int(cond.sum()),
                         hits=len(x),per_1000=len(x)*1000/total,threshold=t))
    return pd.DataFrame(rows)
def distances(d,p,n=4,offset=1):
    # A missing or non-offshore cell at distance r invalidates a disk.
    edge=p.astype('u1')
    edge[[0,-1],:]=0;edge[:,[0,-1]]=0
    v=cv2.distanceTransform(edge,cv2.DIST_L2,cv2.DIST_MASK_PRECISE)
    scale=min(110.56*abs(d['trans'].e),111.31*d['trans'].a*np.cos(np.deg2rad(max(abs(d['y'])))))
    i,j=np.nonzero(p[offset::n,offset::n])
    i=i*n+offset;j=j*n+offset
    good=v[i,j]*scale-.66
    weight=areas(d['y'][i],d['trans'].a,d['trans'].e)*n*n
    z=masks(d,np.ones(len(i),bool),i,j)
    return i,j,good,weight,z
def rates(d,grid,points,name):
    # Exact WGS84 distances to four nearest cells by unit chord and a lower-bound check.
    i,j,good,weight,z=grid
    xp,yp=points
    tree=cKDTree(xyz(xp,yp))
    x,y=d['x'][j],d['y'][i]
    dist=np.full_like(weight,np.inf)
    for k in range(0,len(i),100000):
        s=slice(k,k+100000)
        q,ix=tree.query(xyz(x[s],y[s]),k=1)
        dist[s]=geod(x[s],y[s],xp[ix],yp[ix])
        # Only near a threshold can the spherical ranking change a yes/no outcome.
        for r in RADS:
            b=(dist[s]>r)&(q*6335.4<=r)
            if np.any(b):
                cand=tree.query_ball_point(xyz(x[s][b],y[s][b]),r/6335.4)
                u=np.repeat(np.where(b)[0],list(map(len,cand)))
                v=np.concatenate(cand).astype(int)
                np.minimum.at(dist[s],u,geod(x[s][u],y[s][u],xp[v],yp[v]))
    rows=[]
    for label,test in z.items():
        for r in RADS:
            ok=test&(good>=r)
            hit=ok&(dist<=r)
            rows.append(dict(measure=name,zone=label,radius_km=r,n=int(ok.sum()),hits=int(hit.sum()),
                             km2=weight[ok].sum(),hit_km2=weight[hit].sum(),fraction=weight[hit].sum()/weight[ok].sum()))
    return pd.DataFrame(rows)
def runmain():
    d=read(layers=['rad','flag','sample'])
    i,j,t=target(d)
    p=d['valid']&(shore(d['x'][None,:],d['y'][:,None])>=40.)
    r=p&(d['rad']>=t)
    stats=area_counts(d,p,r,t)
    print(stats.to_string(index=False),flush=True)
    store_csv(stats,'components.csv')
    a,b=np.nonzero(r)
    grid=distances(d,p)
    q=rates(d,grid,(d['x'][b],d['y'][a]),'raw')
    store_csv(q,'raw_rates.csv')
    print(q.pivot(index='zone',columns='radius_km',values='fraction').round(5))
if __name__=='__main__':runmain()
