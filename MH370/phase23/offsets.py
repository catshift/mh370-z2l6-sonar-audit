"""Shift controls using the same flight bearing, search width, quality and local estimator."""
from light import *
def shifted(f,x,y,az,span=.63):
    d,q=points(x,y,span)
    n=len(q)
    v=q.rad.to_numpy(float)
    lon=q.lon.to_numpy()
    lat=q.lat.to_numpy()
    tree=cKDTree(o.xyz(lon,lat))
    @lru_cache(None)
    def snr(j):
        u=np.asarray(tree.query_ball_point(o.xyz(lon[j],lat[j]),10./6335.4))
        dist=o.geod(lon[j],lat[j],lon[u],lat[u])
        bg=v[u[(dist>=3)&(dist<=10)]]
        if len(bg)<200:return np.nan
        return (v[j]-np.median(bg))/(np.median(abs(bg-np.median(bg)))*1.482602218505602)
    # Grid of centers at 3 km: the target cell at 0 is set aside.
    rows=[]
    grid=np.arange(-45.,45.1,3.)
    e,north=np.meshgrid(grid,grid)
    r=np.hypot(e,north)
    sel=((r>=18.1)&(r<=45.))|(r==0)
    e=e[sel];north=north[sel];r=r[sel]
    a,b,_=G.fwd(np.full(len(e),x),np.full(len(e),y),np.rad2deg(np.arctan2(e,north)),r*1000.)
    # No mask error if a swath ends in the comparison region.
    for i,near in enumerate(tree.query_ball_point(o.xyz(a,b),10.1/6335.4)):
        if not len(near):continue
        m=np.array(near)
        u,w=axis(a[i],b[i],az,lon[m],lat[m])
        t=np.hypot(u,w)
        for zone,ok in [('strip',(abs(u)<=8)&(abs(w)<=1.8)),('1.5',t<=1.5),('10',t<=10)]:
            if not ok.any():continue
            j=m[ok][np.argmax(v[m[ok]])]
            iy=np.argmin(abs(d['y']-lat[j]))
            ix=np.argmin(abs(d['x']-lon[j]))
            rows.append(dict(flight=f,zone=zone,east=e[i],north=north[i],n=ok.sum(),
                       snr=snr(int(j)),peak=v[j],cloud=d['cloud'][iy,ix],good=d['good'][iy,ix]))
    return pd.DataFrame(rows)
def evaluate():
    w=pd.read_csv(D/'fixed.csv')
    vals=[]
    for f in w.itertuples():
        vals.append(shifted(f.flight,f.ground_x,f.ground_y,f.az))
    # Same local tests for the marker positions, not independent aircraft predictions.
    q=pd.read_csv(o.HOME/'route.csv')
    for r in q.query("radius==1.5 and label in ['UAE405','UAE343','QTR945','IGO053','SIA346']").itertuples():
        vals.append(shifted('marker_'+r.label,r.plate_x,r.plate_y,0.))
    vals.append(shifted('light',*o.L0,186.))
    a=pd.concat(vals,ignore_index=True)
    a.to_csv(D/'offset_samples.csv.gz',index=False,float_format='%.9g',compression=dict(method='gzip',mtime=0))
    t=pd.read_csv(D/'photometry.csv',dtype={'zone':str}).query("kind=='ray'")
    result=[]
    for (flight,zone),s in a.groupby(['flight','zone']):
        center=(s.east==0)&(s.north==0)
        obs=s[center].iloc[0]
        if not flight.startswith('marker') and flight!='light':
            assert abs(t[(t.flight==flight)&(t.zone==zone)].snr.iloc[0]-obs.snr)<1.e-5
        other=s[~center&s.snr.notna()&(s.n>=obs.n*.8)]
        for label,g in [('all',other),('weather',other[other.cloud==obs.cloud])]:
            if g.empty:continue
            result.append(dict(flight=flight,zone=zone,control=label,snr=obs.snr,peak=obs.peak,
                       cloud=obs.cloud,n=len(g),exceed=(g.snr>=obs.snr).sum(),
                       frac=(g.snr>=obs.snr).mean(),raw_frac=(g.peak>=obs.peak).mean(),
                       over5=(g.snr>=5.).mean(),over8=(g.snr>=8.).mean(),max_snr=g.snr.max()))
    out=pd.DataFrame(result)
    out.to_csv(D/'offset_rates.csv',index=False,float_format='%.9g')
    print(out.query("control=='all' and (zone=='1.5' or (zone=='strip' and flight=='UAE435'))")
                 [['flight','zone','snr','n','exceed','frac','over5','max_snr']].round(4).to_string(index=False))
if __name__=='__main__':evaluate()
