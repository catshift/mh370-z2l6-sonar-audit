"""Measure local point statistics without treating repeated nearest-neighbour cells as independent detections."""
from register import *
from scipy.stats import median_abs_deviation
from itertools import product
def at(d,i,j,n=30):
    a,b=np.mgrid[i-n:i+n+1,j-n:j+n+1]
    assert a.min()>=0 and b.min()>=0
    return pd.DataFrame(dict(row=a.ravel()+d['off'][0],col=b.ravel()+d['off'][1],
          lon=d['x'][b.ravel()],lat=d['y'][a.ravel()],
          **{k:d[k][a,b].ravel() for k in (*LAYERS,'cloud','valid','good')}))
def unique(q):
    # Adjacent copies of (DNB sample index, identical floating-point value) are
    # a single observation proxy. This never infers the original detector row.
    p=q[q.valid].copy()
    p['bin']=0
    # Non-contiguous duplicates with identical values across the same sample index are rare but possible.
    v=p.sort_values(['sample','rad','row','col'])
    v['bin']=v.groupby(['sample','rad']).row.diff().gt(1).cumsum()
    g=v.groupby(['sample','rad','bin'],sort=False)
    t=g[['lon','lat']].mean().reset_index()
    t['pixels']=g.size().to_numpy()
    return t
def features(q,xi,yi,r1=3.,r2=10.,km=1.5):
    w=unique(q)
    dist=geod(xi,yi,w.lon,w.lat)
    u=w[dist<=km]
    f=u.loc[u.rad.idxmax()]
    dist=geod(f.lon,f.lat,w.lon,w.lat)
    z=w[(dist>0)&(dist<=1.2)]
    m=z.loc[z.rad.idxmax()]
    r=w.rad.to_numpy(float)[(dist>=r1)&(dist<=r2)]
    b=np.median(r)
    med=median_abs_deviation(r,scale='normal')
    return dict(x=f.lon,y=f.lat,ncopy=int(f.pixels),peak=f.rad,sample=int(f['sample']),
        offset_km=geod(xi,yi,f.lon,f.lat),x2=m.lon,y2=m.lat,second=m.rad,sample2=int(m['sample']),
        pair_dist=geod(f.lon,f.lat,m.lon,m.lat),n=len(r),bg=b,mad=med,sd=np.std(r,ddof=1),
        excess=f.rad-b,snr=(f.rad-b)/med,ratio=(m.rad-b)/(f.rad-b),
        pair=f.rad+m.rad-2*b,pair_snr=(f.rad+m.rad-2*b)/(med*2**.5))
def positives():
    a=pd.read_csv(HOME/'registration.csv')
    rows=[]
    for k,x,y,novel in [(r.pass_id,r.guess_x,r.guess_y,1) for r in a.query('corr>.7').itertuples()]+[(ID,94.12879,5.36613,0)]:
        d=read(k,(x-.25,y-.25,x+.25,y+.25),LAYERS)
        i,j,_=target(d,x,y)
        q=at(d,i,j,45)
        store_csv(q,f'box{k[5:13]}.csv.gz','%.11g')
        for low,high in [(3,10),(1.5,5),(5,15)]:
            rows.append(dict(id=k,guess_x=x,guess_y=y,mask=novel,inner=low,outer=high,flag=d['flag'][i,j],
                         cloud=d['cloud'][i,j],**features(q,x,y,low,high)))
    z=pd.DataFrame(rows)
    store_csv(z,'positives.csv','%.10g')
    print(z[z.inner==3].T.to_string())
def regional():
    d=read(ID,(90.,1.,98.,9.5))
    v=d['rad']
    c=shore(d['x'][None,:],d['y'][:,None])
    a=(c>=40)&(abs(d['x'][None,:]-X)<=3)&(abs(d['y'][:,None]-Y)<=3)&d['valid']
    raw=target(d)[2]
    # Characterize every component above the reference; also audit near misses via a 0.4 floor.
    rows=[]
    for threshold in [raw,.4]:
        n,label,stats,_=cv2.connectedComponentsWithStats((a&(v>=threshold)).astype('u1'))
        for k in range(1,n):
            j,i,w,h,size=stats[k]
            q=np.s_[i:i+h,j:j+w]
            ix=np.where(label[q]==k)
            peak=np.argmax(v[q][ix])
            u,b=i+ix[0][peak],j+ix[1][peak]
            x,y=d['x'][b],d['y'][u]
            vals=at(d,u,b)
            f=features(vals,x,y,km=.05+np.hypot(.46,.46))
            rows.append(dict(threshold=threshold,component=k,size=size,flag=d['flag'][u,b],good=d['good'][u,b],
                        ir=d['ir'][u,b],shore=c[u,b],km=geod(X,Y,x,y),**f))
    w=pd.DataFrame(rows)
    store_csv(w,'regional.csv','%.9g')
    print(w[w.threshold>.7][['component','size','x','y','km','peak','excess','second','snr','ratio','pair','pair_snr','sample','good']].round(4).to_string(index=False))
if __name__=='__main__':
    positives()
    regional()
