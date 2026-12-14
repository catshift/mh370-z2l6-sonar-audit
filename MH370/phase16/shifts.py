"""Opportunity-matched comparisons for energy peaks in two civil observatories.
These compare a scan over potential coincidences with scans over swapped recordings.
No translation of dB, hit ranks or exposure counts to a likelihood.
"""
from energy import *
import itertools
from scipy.ndimage import maximum_filter1d
STATIONS={'P':[3315,3376],'S':[3250],'V':[3274,3275]}
B=['main','low','high','check']
C=[1486.,1493.,1500.]
LAGS=[0.,30.,60.,90.,120.,180.,240.,300.,360.]
def geometry(source):
    if source=='motion':
        a=pd.read_csv(ROOT/'windows.csv.gz')
        a['lag']=0.
    else:
        b=pd.read_csv(ROOT/'arc.csv.gz')
        a=pd.concat([b.assign(emit=b.emit+lag,lag=lag) for lag in LAGS],ignore_index=True)
    return a
class Bank:
    def __init__(self):
        r=records();p=usable(frames())
        self.order=[3315,3376,3274,3275,3250]
        self.data=np.full((5,96,595,len(B)),np.nan)
        self.start=np.zeros((5,96))
        self.seq=np.zeros((5,96),int)
        raw=p.groupby(['sn','seq'])
        for j,sn in enumerate(self.order):
            for z in r[r.sn.eq(sn)].itertuples():
                cyc=round((z.start-(300 if sn in [3376,3275] else 0))/900.)
                if cyc<0 or cyc>=96:continue
                assert self.start[j,cyc]==0.
                self.start[j,cyc]=z.start
                self.seq[j,cyc]=z.seq
                if sn==3315 and z.seq==59:continue
                a=raw.get_group((sn,z.seq))
                d=a[['local_'+k for k in B]].to_numpy()[:610]
                self.data[j,cyc]=sliding_window_view(d,16,axis=0).max(2)
                assert np.allclose(a.rel.to_numpy()[:610],1.+np.arange(610)*.5)
        assert self.start.all() and np.isnan(self.data[:,:,0,0]).sum()==1
    def cols(self,times,sn):
        j=self.order.index(sn)
        cycles=np.rint((times-(300 if sn in (3376,3275) else 0.))/900.).astype(int)
        ok=(cycles>=0)&(cycles<96)
        cycles=np.clip(cycles,0,95)
        rel=times-self.start[j,cycles]
        ok&=(rel>=6.)&(rel<=301.)
        ix=np.floor(2*rel).astype(int)-9
        # columns point to a run of 16 samples from t-4 (exclusive) up to t+4.
        assert ((ix[ok]>=0)&(ix[ok]<595)).all()
        return ok,j,cycles,ix
def predict(a,codes,flex):
    rows=[]
    for h in codes:
        tmp=[]
        for sn in STATIONS[h]:
            for c in C if flex else [1493.]:
                tmp.append((sn,c,a.emit.to_numpy()+a[f'dist{sn}'].to_numpy()/c))
        rows.append(tmp)
    return rows
def collect(bank,routes,shift=0):
    out=[]
    parts=[]
    for station in routes:
        parts.append([(sn,c,t,bank.cols(t+shift*900,sn)) for sn,c,t in station])
    for (sn,c,t,(i,j,y,x)),(sn2,c2,t2,(i2,j2,y2,x2)) in itertools.product(*parts):
        k=np.flatnonzero(i&i2)
        if len(k):out.append(np.column_stack([k, k*0+j,y[k],x[k],k*0+j2,y2[k],x2[k],t[k],t2[k],k*0.+c,k*0.+c2]))
    if not out:return np.empty((0,11))
    return np.concatenate(out,axis=0)
def matrix(bank,z,shift=0):
    j,y,x,j2,y2,x2=z[:,1:7].T.astype(int)
    a,b=bank.data[j,y+shift,x],bank.data[j2,y2+shift,x2]
    return a,b
def valid(bank,z,side):
    a,b=(1,2) if side==0 else (4,5)
    sn,seq=z[:,[a,b]].T.astype(int)
    return [h for h in range(1,96-seq.max()) if not ((sn==0)&((seq+h)==59)).any()]
def matches(bank,a,codes='PV',flex=False,skip_abs=False):
    r=predict(a,codes,flex)
    raw=collect(bank,r)
    if not len(raw):return [],[]
    # Deduplicate identical sample comparisons, retaining one generating example.
    ids=np.unique(raw[:,1:7].astype(int),axis=0,return_index=True)[1]
    z=raw[ids]
    A,B2=matrix(bank,z)
    W=np.minimum(A,B2)
    assert np.isfinite(W).all()
    top=W.max(0)
    L,R=valid(bank,z,0),valid(bank,z,1)
    common=sorted(set(L)&set(R))
    ref=[]
    for lag in common:
        v1,v2=matrix(bank,z,lag)
        v=np.minimum(v1,v2).max(0)
        assert np.isfinite(v).all()
        ref.append(dict(shift=lag,method='matched',n=len(z),**dict(zip(B,v))))
    if not skip_abs:
        # Preserve UTC offsets. Include all the windows available after an exact shift.
        last=int((86400.-max(t.max() for side in r for sn,c,t in side))//900)
        for lag in range(1,last+1):
            d=collect(bank,r,lag)
            if not len(d):continue
            v1,v2=matrix(bank,d)
            if not np.isfinite(v1).all() or not np.isfinite(v2).all():continue
            ref.append(dict(shift=lag,method='utc',n=len(d),**dict(zip(B,np.minimum(v1,v2).max(0)))))
    rows=[]
    for i,b in enumerate(B):
        best=int(W[:,i].argmax())
        idx,j,y,x,j2,y2,x2=z[best,:7].astype(int)
        t,t2,c,c2=z[best,7:]
        v=a.iloc[idx]
        p=dict(band=b,npaths=len(a),covered=len(np.unique(raw[:,0])),n=len(raw),pairs=len(z),
           score=top[i],ties=int((W[:,i]==top[i]).sum()),one=A[best,i],two=B2[best,i],
           site=v.site,case=v['case'],south=v.south,lon=v.lon,emit=v.emit,lag=v.lag,
           sn=bank.order[j],seq=bank.seq[j,y],t=t,c=c,other=bank.order[j2],seq2=bank.seq[j2,y2],t2=t2,c2=c2)
        for rule in ['matched','utc']:
            vals=np.array([v[b] for v in ref if v['method']==rule])
            if len(vals):
                p[rule+'_n']=len(vals);p[rule+'_ge']=int((vals>=top[i]).sum())
                for level in [10,50,90]:p[rule+str(level)]=np.percentile(vals,level)
        rows.append(p)
    # Independently shift the two stations, testing if ANY pair scores >= observed.
    # Evaluate in 4096-column batches to bound memory.
    counts=np.zeros((len(B),len(L),len(R)),bool)
    for start in range(0,len(z),4096):
        j,y,x,j2,y2,x2=z[start:start+4096,1:7].T.astype(int)
        g=bank.data[j,y+np.asarray(L)[:,None],x]>=top
        h=bank.data[j2,y2+np.asarray(R)[:,None],x2]>=top
        for i in range(len(B)):
            a1=np.ascontiguousarray(g[:,:,i],dtype='f')
            a2=np.ascontiguousarray(h[:,:,i],dtype='f')
            counts[i]|=(a1@a2.T)>0
    for q,u in zip(rows,counts):
        q['ind_n']=u.size;q['ind_ge']=int(u.sum())
        assert sum(u[L.index(h),R.index(h)] for h in common)==q['matched_ge']
    return rows,ref
def execute():
    start=time.perf_counter()
    bank=Bank();sums=[];allref=[]
    for src,codes,flex in itertools.product(['motion','arc'],['PV','PS'],[False,True]):
        a=geometry(src)
        p,r=matches(bank,a,codes,flex,flex)
        keys=dict(source=src,pair=codes,variable=flex)
        sums.extend([dict(**keys,**q) for q in p]);allref.extend([dict(**keys,**q) for q in r])
        if p:print(keys,p[0]['pairs'],round(p[0]['score'],3),p[0]['matched_ge'],p[0]['matched_n'],round(time.perf_counter()-start,1),flush=True)
    pd.DataFrame(sums).to_csv(ROOT/'swaps.csv',index=False,float_format='%.7f',lineterminator='\n')
    pd.DataFrame(allref).to_csv(ROOT/'reference.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':execute()
