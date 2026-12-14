"""Read BHZ records, audit missing samples, and compare predeclared 2–7 Hz peaks."""
from geometry93 import *
from scipy.signal import butter,sosfiltfilt
sys.path.insert(0,str(C/'deps'))
from pymseed import MS3TraceList
def metadata():
    rows=[]
    for net,k,loc,x,y,fs in ST:
        t=(C/(k+'_0308.txt')).read_text().strip().splitlines()[1].split('|')
        assert t[:4]==[net,k,loc,'BHZ'] and float(t[14])==fs and abs(x-float(t[5]))<.0001 and abs(y-float(t[4]))<.0001
        rows.append(dict(station=k,net=net,loc=loc,fs=fs,x=float(t[5]),y=float(t[4]),elev=float(t[6]),sens=float(t[11]),
                         units=t[13],freq=float(t[12]),begin=t[15],end=t[16]))
    return pd.DataFrame(rows)
def decode(r,gain,epoch=None,folder=C):
    date=r.day
    ns=pd.Timestamp('2014-'+date[:2]+'-'+date[2:]+'T00:00:00Z' if epoch is None else epoch).value
    path=folder/r.file
    assert hashlib.sha256(path.read_bytes()).hexdigest()==r.sha256
    fs=r.fs
    d=np.full(8400*fs,np.nan)
    segments=0
    overlap=0
    max_time_error=0
    for t in MS3TraceList.from_file(str(path),unpack_data=True):
        assert t.sourceid==f'FDSN:{r.net}_{r.station}_{r.loc}_B_H_Z'
        for seg in t:
            assert seg.samprate==fs
            offset=(seg.starttime-ns)*1.e-9
            start=round(offset*fs)
            max_time_error=max(max_time_error,abs(offset-start/fs))
            b=np.asarray(seg.datasamples)
            left=max(0,start);right=min(len(d),start+len(b))
            assert right>left
            overlap+=np.sum(np.isfinite(d[left:right]))
            d[left:right]=b[left-start:right-start]
            segments+=1
    missing=~np.isfinite(d)
    j=np.flatnonzero(np.diff(np.r_[False,missing,False]))
    longest=max(np.diff(j)[::2],default=0)/fs
    data=np.interp(np.arange(len(d)),np.flatnonzero(~missing),d[~missing])/gain
    assert np.std(data)>0
    v=dict(day=date,station=r.station,fs=fs,segments=segments,overlap=overlap,max_round_s=max_time_error,
           missing=missing.sum(),fraction=missing.mean(),longest_s=longest,first=np.argmax(~missing),last=len(d)-1-np.argmax(~missing[::-1]),rms_counts=np.std(d[~missing]))
    return data,missing,v
def cache():
    a=pd.read_csv(P/'all.csv',dtype={'day':str,'loc':str})
    assert not a.duplicated(['station','day']).any()
    meta=metadata()
    meta.to_csv(P/'channels.csv',index=False)
    rows=[]
    for r in a.itertuples():
        v,m,k=decode(r,meta.set_index('station').loc[r.station,'sens'])
        np.savez(C/(r.day+r.station+'.npz'),v=v,m=m)
        rows.append(k)
    b=pd.DataFrame(rows)
    b.to_csv(P/'quality.csv',index=False,float_format='%.10g')
    print(b.groupby('station').agg({'longest_s':'max','overlap':'max','fraction':'max','segments':'max','max_round_s':'max'}))
    print(b[b.fraction>.001].round(3).to_string(index=False))
def raw(day,i):
    p=C/(day+ST[i][1]+'.npz')
    if not p.exists():return None,None
    with np.load(p) as z:
        return z['v'],z['m']
def energies(day,i,band=(2.,7.)):
    v,m=raw(day,i)
    if v is None:return None,None
    return levels(v,m,i,band)
def levels(v,m,i,band=(2.,7.)):
    fs=ST[i][-1]
    y=sosfiltfilt(butter(4,band,btype='bandpass',fs=fs,output='sos'),v)
    # Start at whole half-seconds. Squared velocity averaged over the following 8s.
    c=np.r_[0.,np.cumsum(y*y)][::fs//2]
    w=np.r_[0,np.cumsum(m)][::fs//2]
    e=(c[16:]-c[:-16])/(fs*8)
    gap=(w[16:]-w[:-16])>0
    # Allow the single interpolated endpoint at the start, far outside the analysis.
    return e,gap
def station(t,e,gap,width=20):
    # Local background: 22 eight-second windows on either side, leaving a buffer around the target interval.
    b=np.r_[np.arange(-204,-28,8),np.arange(28,204,8)]
    centre=np.rint(t*2).astype(int)[:,None]
    ix=centre+np.arange(-width*2,width*2+1)
    bg=centre+2*b
    assert min(ix.min(),bg.min())>=0 and max(ix.max(),bg.max())<len(e)
    noise=np.median(e[bg],axis=1)
    peak=e[ix].max(axis=1)
    arrival=ix[np.arange(len(ix)),e[ix].argmax(axis=1)]*.5
    score=10*np.log10(peak/noise)
    score[gap[ix].any(axis=1)|gap[bg].any(axis=1)]=np.nan
    return score,arrival,noise,peak
def evaluate_day(day,a,shifts,band=(2.,7.)):
    q=pd.DataFrame(dict(day=day,case=np.tile(a.case,len(shifts)),shift=np.repeat(shifts,len(a))))
    ks=[]
    for i,(_,s,*_) in enumerate(ST):
        ks.append(s)
        e,gap=energies(day,i,band)
        if e is None:
            q[s]=np.nan
            continue
        t=np.tile(a[s].values,len(shifts))+q['shift'].values
        k,w,noise,peak=station(t,e,gap)
        q[s]=k;q[s+'_at']=w
        q[s+'_bg']=np.sqrt(noise)*1e9
        q[s+'_peak']=np.sqrt(peak)*1e9
    def combine(lab):
        scores=q[lab].values
        return np.sort(np.where(np.isnan(scores),-np.inf,scores),axis=1)[:,::-1]
    count=q[ks].notna().sum(axis=1)
    q['valid']=count
    q['island_two']=combine(ks[:3])[:,1]
    q['island_three']=combine(ks[:3])[:,2]
    q['two']=combine(ks)[:,1]
    q['three']=combine(ks)[:,2]
    return q.replace([np.inf,-np.inf],np.nan)
def rank(t):
    rows=[]
    for typ,u in [('fixed',t[t.case==0]),('forward',t[t.case!=0])]:
        for name in ['two','three','island_two','island_three']:
            for nst in ([4] if not name.startswith('island_') else [3]):
                z=u[u.valid>=nst].dropna(subset=[name]).copy()
                best=z.loc[z.groupby(['day','shift'])[name].idxmax()]
                b=best[(best.day=='0308')&(best['shift']==0)].iloc[0]
                for ref,q in [('days',best[(best.day!='0308')&(best['shift']==0)]),
                            ('time',best[(best.day=='0308')&(best['shift']!=0)]),
                            ('both',best[(best.day!='0308')&(best['shift']!=0)])]:
                    rows.append(dict(test=typ,metric=name,stations=nst,event=b[name],case=b['case'],compare=ref,n=len(q),ge=(q[name]>=b[name]).sum(),
                              med=q[name].median(),p95=q[name].quantile(.95),hi=q[name].max()))
    return pd.DataFrame(rows)
def run():
    cache()
    a=pd.read_csv(P/'arrivals.csv')
    shifts=np.r_[-1200:2401:60]
    z=pd.concat([evaluate_day(day,a,shifts) for day in DAYS],ignore_index=True)
    z.to_csv(P/'series.csv.gz',index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    u=z[(z.day=='0308')&(z['shift']==0)]
    u.to_csv(P/'event_peaks.csv',index=False,float_format='%.10g')
    print(u.round(3).iloc[-1].to_dict())
    t=rank(z)
    print(t[t['compare']!='both'].round(3).to_string(index=False))
    t.to_csv(P/'comparison.csv',index=False,float_format='%.10g')
if __name__=='__main__':run()
