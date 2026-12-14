"""Relative band energies only, no assumption of calibrated sound pressure."""
from inventory import *
from scipy import fft
from scipy.signal.windows import hann
from numpy.lib.stride_tricks import sliding_window_view
BANDS={'main':(10,40),'low':(10,20),'high':(20,40),'check':(40,80),'deep':(5,15),'wide':(5,80)}
CONTROLS=[5624,18181,19093]
FRAMES=CACHE/'frames';FRAMES.mkdir(exist_ok=True)
def data(row):
    with zipfile.ZipFile(CACHE/row.archive) as z:b=z.read(row.path)
    assert hashlib.sha256(b).hexdigest()==row.sha256
    x,fs,dur,t,tb=split(b)
    assert fs==row.rate==6000 and len(x)==row.count
    return (x.astype('d')-x.mean())*(5./65536.),fs
def read(row):
    f=FRAMES/(row.sha256[:20]+'_h2_v1.npz')
    if f.exists():
        with np.load(f) as d:return d['t'],d['power']
    x,fs=data(row);n=fs*2
    w=hann(n,sym=False)
    v=sliding_window_view(x,n)[::fs//2]
    # Window-centred, one-sided V^2/Hz. Retain 0-100 Hz at 0.5 Hz spacing.
    z=fft.rfft(v*w,axis=1)
    y=(abs(z[:,:201])**2)*2./(fs*np.dot(w,w))
    y[:,0]*=.5
    t=np.arange(len(y))*.5+1.
    assert np.isfinite(y).all()
    np.savez(f,t=t,power=y)
    return t,y
def one(row):
    t,power=read(row)
    d=pd.DataFrame(dict(sn=row.sn,seq=row.seq,t=row.start+t,rel=t))
    for label,(low,high) in BANDS.items():
        y=10.*np.log10(power[:,2*low:2*high].sum(1)*.5)
        d[label]=y
        d['local_'+label]=y-np.median(y)
    return d
def full():
    t0=time.perf_counter()
    with cf.ThreadPoolExecutor(4) as pool:
        a=[]
        for d in pool.map(one,records().itertuples()):
            a.append(d)
            if len(a)%60==0:print(len(a),round(time.perf_counter()-t0,1),flush=True)
    p=pd.concat(a,ignore_index=True)
    assert p.groupby(['sn','seq']).ngroups==540
    assert not p.duplicated(['sn','t']).any()
    p.to_csv(CACHE/'all_frames.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0,compresslevel=2))
    return p
def frames():return pd.read_csv(CACHE/'all_frames.csv.gz')
def usable(p):
    # One nearly constant stream, despite a 'data is ok' ASCII trailer.
    bad=records().query('abs(avg-32768)>1500')
    keys=set(zip(bad.sn,bad.seq))
    other=p[p.main < -150.]
    assert keys==set(zip(other.sn,other.seq))=={(3315,59)}
    return p.loc[~(p.sn.eq(3315)&p.seq.eq(59))]
def audit(p):
    p=usable(p)
    d=p[(p.sn==3315)&(p.t>=0)&(p.t<86400)]
    rows=[]
    for u in CONTROLS:
        y=d[abs(d.t-u)<=4.]
        assert len(y)>0
        for band in BANDS:
            k='local_'+band
            b=y.loc[y[k].idxmax()]
            wider=d[abs(d.t-u)<=30.]
            w=wider.loc[wider[k].idxmax()]
            other=d[(d.seq!=b.seq)]
            # Also compare maxima from nonoverlapping eight-second bins, excluding short edge bins.
            z=other.groupby(['seq',np.floor((other.rel-1.)/8.)])[k].agg(['max','size'])
            z=z[z['size']==16]['max']
            rows.append(dict(target=utc(u),seconds=u,band=band,seq=b.seq,at=b.t,error=b.t-u,relative_db=b[k],
                   absolute_dbV2=b[band],peak30=w.t-u,db30=w[k],n=len(z),higher=sum(z>=b[k]),day_pct=100*np.mean(other[k]<b[k])))
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'controls.csv',index=False,float_format='%.6f',lineterminator='\n')
    print(q[q.band.isin(['main','low','high'])][['target','band','error','relative_db','peak30','db30','higher','n']].round(2).to_string(index=False))
    rows=[]
    for (sn,seq),g in p.groupby(['sn','seq']):
        for b in BANDS:
            a=g.loc[g[b].idxmax()]
            rows.append(dict(sn=sn,seq=seq,band=b,peak=a.t,utc=utc(a.t),db=a[b],rel=a['local_'+b],median=g[b].median()))
    pd.DataFrame(rows).to_csv(ROOT/'block_peaks.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':audit(full())
