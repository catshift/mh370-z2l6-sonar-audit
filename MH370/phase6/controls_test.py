"""Can 5 m mosaics recover known sites? Matched local disks, three measures and two-sensor overlap."""
from study import *
from geolocate import markers
from itertools import combinations
from functools import lru_cache
cv2.setNumThreads(1)
@lru_cache(None)
def disk(r):
    yy,xx=np.mgrid[-r:r+1,-r:r+1]
    return (xx**2+yy**2<=r*r).astype('u1')
def agree(a,b,r):
    ok=(a>-90)&(b>-90)
    # Center anchored in sensor a. A strong b peak can be up to r pixels from the a peak.
    return np.where(ok,np.minimum(a,cv2.dilate(b,disk(r))),-100.)
@lru_cache(None)
def neighbors(r,n,large):
    # 16 controls per ring. Large-scale probes are separate due to coarser 2022 maps.
    rings=(700,1100,1500) if large else (350,550,800)
    offsets=[(0,0)]
    for j,d in enumerate(rings):
        for theta in np.arange(16)*np.pi/8+j*.2:
            offsets.append((round(d*np.cos(theta)/5),round(d*np.sin(theta)/5)))
    j,i=np.where(disk(r//5))
    return (np.array([x for x,y in offsets])[:,None]+n+i[None,:]-r//5,
            n-np.array([y for x,y in offsets])[:,None]+j[None,:]-r//5)
def test(f,r,large):
    x,y=neighbors(r,f.shape[0]//2,large)
    points=f[y,x]
    maxima=points.max(axis=1)
    frac=(points>-90).mean(axis=1)
    valid=frac>=.70
    ref=maxima[1:][valid[1:]]
    value=maxima[0];k=np.argmax(points[0])
    rank=(np.sum(ref<value)+.5*np.sum(ref==value))/max(1,len(ref))
    return dict(radius_m=r,valid=frac[0],score=float(value) if value>-90 else np.nan,
        dx_m=(x[0,k]-f.shape[1]//2)*5 if value>-90 else np.nan,
        dy_m=(f.shape[0]//2-y[0,k])*5 if value>-90 else np.nan,
        nref=len(ref),median_ref=np.median(ref) if len(ref) else np.nan,max_ref=ref.max() if len(ref) else np.nan,
        local_rank=rank if valid[0] and len(ref)>=12 else np.nan)
def observations(a):
    sites=list(controls().itertuples())
    for c in sites:yield dict(name=c.name,x=c.x,y=c.y,origin=c.origin,known=c.ref or '',kind='GA' if c.origin!='museum' else 'museum')
    for c in markers().itertuples():
        if c.id.startswith('GA_'):yield dict(name=c.id,x=c.x,y=c.y,origin='Go',known='',kind=c.kind)
def evaluation(a,site):
    large=site['kind'] in ('human','geo')
    radii=[125,250,400] if large else [40,75,120]
    R=2250 if large else 1220
    maps={}
    for key,raster in a.items():
        q=window(raster,site['x'],site['y'],R=R)
        if not usable(q).any():continue
        s,p,g,v=contrast(q,key)
        maps[key]=s
        for metric,m in [('mean3',s),('pixel',p),('count',g)]:
            for r in radii:
                yield site|dict(sensor=key,metric=metric)|test(m,r,large)
    for x,y in combinations(maps,2):
        for j in (0,4,8,15):
            s=agree(maps[x],maps[y],j)
            for r in radii:yield site|dict(sensor=x+'+'+y,metric='pair%d'%(j*5))|test(s,r,large)
def summarize(df):
    q=df.query('radius_m==75 and metric in ["mean3","pair40","pixel","count"]')
    p=q[(q.known!='')&q.score.notna()].copy()
    p.loc[p.kind=='GA','name']=p.known+'-GA'
    print(p[p.metric.isin(['mean3','pair40'])][['name','sensor','metric','valid','score','dx_m','dy_m','nref','median_ref','max_ref','local_rank']].round(3).to_string(index=False))
    print(q[(q.kind=='GA')&(q.origin==q.sensor)].groupby(['metric']).local_rank.agg(['count','median','mean']))
    return q
def report(df):
    # At most one comparison per sensor per site. Do not pool multiple sensors as independent observations.
    out=[]
    for kind,rows in df.groupby('kind'):
        for label,selection in [('acquisition',rows.sensor==rows.origin)]+[(k,rows.sensor==k) for k in sorted(rows.sensor.unique())]:
            for (metric,r),q in rows[selection].groupby(['metric','radius_m']):
                s=q.local_rank.dropna()
                if s.empty:continue
                out.append(dict(group=kind,choice=label,metric=metric,radius_m=r,n=len(s),
                                med=s.median(),mean=s.mean(),over_90=(s>=.90).sum(),over_95=(s>=.95).sum(),best=(s==1).sum()))
    return pd.DataFrame(out)
def main():
    with rio.Env(GDAL_CACHEMAX=350000000),ExitStack() as stack:
        a=opens(stack)
        rows=[row for site in observations(a) for row in evaluation(a,site)]
    s=pd.DataFrame(rows);summarize(s)
    if len(a)==4:
        s.to_csv(HOME/'response.csv',index=False,float_format='%.7f')
        report(s).to_csv(HOME/'response_groups.csv',index=False,float_format='%.5f')
    else:s.to_csv(CACHE/'pilot.csv',index=False,float_format='%.7f')
if __name__=='__main__':main()
