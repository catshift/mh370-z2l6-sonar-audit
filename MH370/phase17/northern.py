"""Secondary checks only. New time-bearing intersections found after changing the thresholds."""
from signals_match import *
from extended_match import E
import seawater as sw
from concurrent.futures import ThreadPoolExecutor
def environment(row):
    p=sw.path(row.angle,row.distance)
    res={}
    for k in ['axis','surface','fastest','z1000']:
        sec=np.mean(1./p[k].to_numpy())*row.distance
        res[k]=row.emit+sec-row.t
    return res
def randoms():
    h0=h.published().query("source=='Table1'")
    rng=np.random.default_rng(241208)
    times=h0.t.values;angles=h0.bearing.values
    perm=np.argsort(rng.random((50000,len(times))),axis=1)
    idx=np.arange(len(times))
    data=[]
    for k in ['coarse','full']:
        raw=np.load(D/'.cache'/('bigger_'+k+'.npz'))
        lo,la,t=raw['x'],raw['y'],raw['emit']
        ang,dist=h.bearing(lo,la)
        left=t+dist/1500.-5.;right=t+dist/1486.+5.
        score,ratio=raw['score'],raw['ratio']
        # Record minimum timing score of any hit in each time–angle cell.
        for tol,cap in ((1,10),(3,10),(1,20),(3,20)):
            cells=np.full((len(idx),len(idx)),np.inf)
            counts=np.zeros_like(cells)
            for i,b in enumerate(angles):
                keep=np.flatnonzero((np.abs(ang-b)<=tol)&(score<=cap))
                if len(keep):
                    l,v,q=left[keep],right[keep],ratio[keep]
                    for j,t in enumerate(times):
                        mask=q[(l<=t)&(v>=t)]
                        if mask.size:cells[i,j]=mask.min()
            for mt in [1,2]:
                a=cells<=mt;observed=a.trace()
                values=a[idx,perm].sum(1)
                data.append(dict(dataset=k,tol=tol,cap=cap,limit=mt,n=int(observed),avg=values.mean(),any=(values>0).mean(),
                           ge=(values>=observed).mean(),trials=len(values)))
    d=pd.DataFrame(data)
    d.to_csv(E/'shuffled.csv',index=False,float_format='%.8f',lineterminator='\n')
    print(d.query("dataset=='full'").round(3).to_string(index=False),flush=True)
def audio_checks(a):
    bank=shf.Bank()
    res=[]
    for (src,tag),p in a.groupby(['dataset','tag']):
        p=p.copy()
        p['lon']=p.x;p['south']=-p.y
        for sn,d in w.index(p.x.values,p.y.values).items():p[f'dist{sn}']=d
        for score,tol in [(10,2),(20,1),(20,2)]:
            q=p[(p.score<=score)&(p.ratio<=tol)].reset_index(drop=True)
            if not len(q):continue
            for key in ['P','V','PV','PS']:
                fields=dict(dataset=src,tag=tag,cap=score,limit=tol,stations=key,n=len(q))
                z=shf.collect(bank,shf.predict(q,key if len(key)==2 else key*2,False))
                if len(key)==1 and len(z):z=z[z[:,1]==z[:,4]]
                row=dict(**fields,visible=len(np.unique(z[:,0])))
                if len(z)>0:
                    z=z[np.unique(z[:,1:7],axis=0,return_index=True)[1]]
                    def peak(offset):return np.minimum(*shf.matrix(bank,z,offset))[:,0].max()
                    value=peak(0)
                    alt=np.array([peak(h) for h in sorted(set(shf.valid(bank,z,0))&set(shf.valid(bank,z,1)))])
                    assert np.isfinite(value) and np.all(np.isfinite(alt))
                    row.update(windows=len(z),peak=value,ge=int((alt>=value).sum()),controls=len(alt))
                res.append(row)
    b=pd.DataFrame(res)
    b.to_csv(E/'acoustic.csv',index=False,float_format='%.7f',lineterminator='\n')
    print(b.query("cap==20 and limit==2 and dataset=='full'").round(3).to_string(index=False),flush=True)
def run():
    t=pd.read_csv(E/'matches.csv.gz')
    assert t.rule.eq(2).all()
    audio_checks(t)
    sw.speed()
    with ThreadPoolExecutor(4) as pool:d=pd.DataFrame(list(pool.map(environment,t.itertuples())))
    a=pd.concat([t,d],axis=1)
    a.to_csv(E/'profiles.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    print(a.assign(hit1=abs(a.axis)<=5,hit2=abs(a.z1000)<=5).groupby(['dataset','tag']).agg(n=('t','size'),axis_hits=('hit1','sum'),z=('hit2','sum')).to_string(),flush=True)
    randoms()
if __name__=='__main__':run()
