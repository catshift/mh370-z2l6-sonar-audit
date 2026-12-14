"""Point-source census in the dark part of each pass, independently combining replicated cells."""
from passes import *
from scipy.stats import median_abs_deviation
from scipy.spatial import cKDTree
from time import monotonic
def unique(d):
    # Like phase18/peaks.unique, but group the entire crop before selecting any peaks.
    i,j=np.where(d['valid'])
    s0=d['sample'][i,j]
    v0=d['rad'][i,j]
    k=np.lexsort((v0,s0))  # stable row/col order inside value
    i,j,v0,s0=i[k],j[k],v0[k],s0[k]
    cuts=np.r_[0,1+np.flatnonzero((np.diff(i)>1)|(v0[:-1]!=v0[1:])|(s0[:-1]!=s0[1:]))]
    n=np.diff(np.r_[cuts,len(i)])
    a=np.add.reduceat(i,cuts)/n
    b=np.add.reduceat(j,cuts)/n
    x=d['trans'].c+(b+.5)*d['trans'].a
    y=d['trans'].f+(a+.5)*d['trans'].e
    return i[cuts],j[cuts],x,y,v0[cuts].astype(float),s0[cuts],n
def spots(d,delta,threshold):
    i,j,x,y,v,smp,n=unique(d)
    keep=d['water'][i,j]&d['dark'][i,j]&(v>=.4)
    if not keep.any():return []
    # Test the first replicated cell for membership in a map local maximum, then compare the
    # de-duplicated centroids in a 1.2 km radius. Strictly wider than one original sample.
    high=cv2.dilate(np.where(d['valid'],d['rad'],-np.inf),np.ones((3,3),'u1'))
    keep&=(v>=high[i,j])
    ix=np.flatnonzero(keep)
    if not len(ix):return []
    coords=s.xyz(x,y)
    tree=cKDTree(coords)
    nb=tree.query_ball_point(coords[ix],1.21/6335.4)
    peaks=[]
    for k,g in zip(ix,nb):
        w=np.asarray(g)
        u=w[(w!=k)&(v[w]>=v[k])]
        if not len(u) or np.min(s.geod(x[k],y[k],x[u],y[u]))>1.2:peaks.append(k)
    rows=[]
    for start in range(0,len(peaks),500):
        search=peaks[start:start+500]
        nb=tree.query_ball_point(coords[search],10./6335.4)
        for k,g in zip(search,nb):
            q=np.array(g)
            # Chord length bounds; use ellipsoid distances only where membership is uncertain.
            r=6371.0*np.linalg.norm(coords[q]-coords[k],axis=1)
            R=(abs(r-10)<.08)|(abs(r-3)<.025)|(r<1.25)
            r[R]=s.geod(x[q[R]],y[q[R]],x[k],y[k])
            bg=v[q[(r>=3)&(r<=10)]]
            z=q[(r>0)&(r<=1.2)]
            if len(bg)<200 or not len(z): continue
            m=z[v[z].argmax()]
            b=np.median(bg)
            e=v[k]-b
            if e<.35 and v[k]<threshold:continue
            sig=np.median(abs(bg-b))/.6744897501960817
            if sig<=0.:continue
            ii,jj=i[k],j[k]
            rad2=v[m]
            rows.append(dict(delta=delta,x=x[k],y=y[k],ncopy=n[k],peak=v[k],sample=smp[k],
                flag=d['flag'][ii,jj],good=d['good'][ii,jj],clean=d['clean'][ii,jj],cloud=d['cloud'][ii,jj],
                x2=x[m],y2=y[m],second=rad2,sample2=smp[m],pair_dist=s.geod(x[k],y[k],x[m],y[m]),
                n=len(bg),bg=b,mad=sig,excess=e,snr=e/sig,ratio=(rad2-b)/e if e else np.nan,
                pair=e+rad2-b,km=s.geod(*orb.L0,x[k],y[k]),raw=v[k]>=threshold))
    return rows
def detect(folder=HERE):
    a=refs()
    batches=[]
    key=sha256(Path(__file__).read_bytes()+(HERE/'passes.py').read_bytes()).hexdigest()[:10]
    begin=monotonic()
    for row in sources(folder).itertuples():
        path=CACHE/f'{row.id}_{key}.json'
        if path.exists():q=pd.read_json(path,orient='records',precise_float=True)
        else:
            d=read(row.id)
            if not (d['valid']&d['dark']&d['water']).any():continue
            q=pd.DataFrame(spots(d,row.delta,a['raw']))
            q.to_json(path,orient='records',double_precision=15)
            print(row.delta,len(q),round(monotonic()-begin,1),flush=True)
        if not q.empty:batches.append(q)
    q=pd.concat(batches,ignore_index=True)
    write(q,folder/'spots.csv.gz','%.11g')
    if folder!=HERE:return q
    pos=pd.read_csv(s.HOME/'positives.csv').query('inner==3')
    r=pos[pos.id==s.ID].iloc[0]
    h=q.query('delta==0 and km<1').iloc[0]
    for k in 'snr ratio peak second n sample sample2 bg mad pair excess'.split():
        assert abs(r[k]-h[k])<1.e-6,(k,r[k],h[k])
    print('Reproduced event',h.km,h.snr,flush=True)
    print(q.query('clean and snr>8 and excess>.4').sort_values('km')[['delta','km','good','sample','peak','snr','excess','n']].head(12).round(3).to_string(index=False))
if __name__=='__main__':detect()
