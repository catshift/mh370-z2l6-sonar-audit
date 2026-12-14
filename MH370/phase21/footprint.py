"""Controls for searching the union of archived flight projections. No fitting to the nights."""
from passes import *
RADS=(1,2,5,10,22,50)
FILTER=['pure','dark','valid']
def points():
    # Freeze the locations on the incident night, including the scan-time correction.
    yield 'disk',np.array([orb.L0])
    for h in ['last','all']:
        a=pd.read_csv(HERE.parent/'phase19'/f'overpass_{h}.csv.gz')
        for k in [6,10,20,np.inf]:
            q=a[a.score<=k]
            for phase in ['normal','late','any']:
                if h=='all' and (phase!='any' or k>10): continue
                if phase=='late' and k>10:continue
                z=q if phase=='any' else q[q.phase==phase]
                yield f'{h}_{phase}_{k:g}',z[['px','py']].to_numpy()
def near(p,x,y):
    u,v=p.T
    tree=cKDTree(s.xyz(u,v))
    out=np.full(len(x),np.inf)
    # Filter to the bounding box, then to a chord bound. Exact WGS84 for a binary decision.
    b=np.flatnonzero((x>=u.min()-.5)&(x<=u.max()+.5)&(y>=v.min()-.5)&(y<=v.max()+.5))
    for block in range(0,len(b),80000):
        q=b[block:block+80000]
        d,ix=tree.query(s.xyz(x[q],y[q]),distance_upper_bound=50./6335.4)
        z=np.isfinite(d)
        t=q[z]; i=ix[z]
        out[t]=s.geod(x[t],y[t],u[i],v[i])
        for r in RADS:
            k=t[(out[t]>r)&(d[z]*6335.4<=r)]
            if not len(k):continue
            j=tree.query_ball_point(s.xyz(x[k],y[k]),r/6335.4)
            m=np.repeat(k,list(map(len,j)))
            n=np.concatenate(j).astype(int)
            np.minimum.at(out,m,s.geod(x[m],y[m],u[n],v[n]))
    return out
def zones(d):
    i,j=np.nonzero(d['water'])
    x=d['x'][j];y=d['y'][i]
    weights=s.areas(y,d['trans'].a,d['trans'].e)
    for name,p in points():
        dd=near(p,x,y)
        for r in RADS:
            if name!='disk' and r==50:continue
            if name.startswith('all') and r==22:continue
            k=np.where(dd<=r)[0]
            yield name,r,len(p),i[k],j[k],weights[k]
    yield 'ocean',0,0,i,j,weights
def memberships(d,q):
    z=list(zones(d))
    pops=[]
    for name,p in points():
        dd=near(p,q.x.to_numpy(),q.y.to_numpy())
        pops.append((name,dd))
    pops.append(('ocean',np.zeros(len(q))))
    return z,dict(pops)
def indices(d,a):
    i=np.rint((d['y']-a['y'][0])/a['trans'].e).astype(int)
    j=np.rint((d['x']-a['x'][0])/a['trans'].a).astype(int)
    ey=np.max(abs((d['y']-a['y'][0])-a['trans'].e*i))*111.
    ex=np.max(abs((d['x']-a['x'][0])-a['trans'].a*j))*111.
    assert max(ex,ey)<.01
    return i,j,float(np.hypot(ex,ey))
def evaluate(folder=HERE):
    r=refs()
    d=read(s.ID)
    q=pd.read_csv(folder/'spots.csv.gz')
    event=pd.read_csv(HERE/'spots.csv.gz').query('delta==0 and km<1').iloc[0]
    z,m=memberships(d,q)
    results=[]
    for row in sources(folder).itertuples():
        a=read(row.id)
        iy,ix,e=indices(d,a)
        def align(v,fill):
            w=np.full(d['water'].shape,fill,dtype=v.dtype)
            c=(iy>=0)&(iy<len(v))
            b=(ix>=0)&(ix<v.shape[1])
            w[np.ix_(c,b)]=v[np.ix_(iy[c],ix[b])]
            return w
        valid=align(a['valid']&a['water'],False)
        masks=dict(valid=valid,dark=valid&align(a['dark']&a['clean'],False),pure=valid&align(a['pure'],False))
        rad=align(a['rad'],-np.inf)
        loc=np.flatnonzero(q.delta==row.delta)
        qq=q.iloc[loc]
        peak=qq.raw.to_numpy()
        match=peak&(qq.snr.to_numpy()>=event.snr)&(qq.excess.to_numpy()>=event.excess)
        excess=(qq.snr.to_numpy()>=8.)&(qq.excess.to_numpy()>=.4)
        for name,radius,n,i,j,w in z:
            test=m[name][loc]<=radius
            rr=rad[i,j]
            base=dict(delta=row.delta,zone=name,radius=radius,predictions=n,area=w.sum(),pixel_shift=e)
            for f in FILTER:
                sel=masks[f][i,j]
                if not sel.any():continue
                raw=rr[sel]
                anyhit=np.max(raw)
                out=dict(**base,quality=f,covered=w[sel].sum(),coverage=w[sel].sum()/w.sum(),
                    high=anyhit,hits=np.sum(raw>=r['raw']),fraction=np.mean(raw>=r['raw']))
                if f!='valid':
                    use=test&(qq.good if f=='pure' else qq.clean).to_numpy(bool)
                    out.update(peaks=(use&peak).sum(),strong=(use&match).sum(),contrast=(use&excess).sum(),
                              match_pair=(use&match&(qq.pair.to_numpy()>=event.pair)).sum(),
                              mask_snr=qq.snr[use].max())
                results.append(out)
    out=pd.DataFrame(results)
    print('maximum grid offset',out.pixel_shift.max())
    write(out,folder/'observed.csv.gz','%.10g')
    return out
def summarize(a,folder=HERE):
    keys=['zone','radius','quality']
    picks=[]
    for angle in ['repeat','all']:
        for limit in [.5,.8,.95]:
            b=a[(a.delta!=0)&(a.coverage>=limit)]
            if angle=='repeat':b=b[b.delta%16==0]
            for key,g in b.groupby(keys):
                r=dict(zip(keys,key),passes=angle,min_cover=limit,n=len(g),area=g.area.iloc[0],
                       avg_cover=g.coverage.mean(),exposed_km2=g.covered.sum(),n_raw=(g.hits>0).sum())
                if key[-1]!='valid':
                    for k in ['peaks','strong','contrast','match_pair']:
                        r['n_'+k]=(g[k]>0).sum()
                        r['total_'+k]=int(g[k].sum())
                picks.append(r)
    out=pd.DataFrame(picks)
    write(out,folder/'frequency.csv')
    print(out.query("min_cover==.8 and passes=='all' and quality!='valid' and (zone=='disk' or (zone in ['last_any_6','last_any_10','last_normal_10'] and radius in [1,5,22]))")
          [['quality','zone','radius','n','area','n_raw','n_strong','n_contrast']].round(1).to_string(index=False))
if __name__=='__main__':
    a=pd.read_csv(HERE/'observed.csv.gz') if 'summary' in sys.argv else evaluate()
    summarize(a)
