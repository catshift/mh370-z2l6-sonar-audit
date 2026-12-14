"""Use the high end of BRAN daily depth profiles to challenge the wide-speed hits.
At each horizontal location, independently take the fastest available layer.
This is a diagnostic only; no assertion of a true propagation bound.
"""
from signals_match import *
import seawater as sw
import concurrent.futures as cf
def process(v):
    path=sw.path(v.angle,v.distance)
    result=dict(idx=v.idx,fastest=path.fastest.max(),axis_min=path.axis.min())
    for k in ['axis','surface','fastest','z1000']:
        delay=v.distance*np.mean(1./path[k].to_numpy())
        result[k+'_mps']=v.distance/delay
        result[k+'_late_s']=v.emit+delay-2342.
    return result
def main():
    t=pd.read_csv(D/'h01_cases.csv.gz')
    assert len(t)==1096 and t.i.eq(1).all() and t['mode'].eq('wide').all()
    sw.speed()
    s=time.monotonic()
    with cf.ThreadPoolExecutor(4) as p:result=pd.DataFrame(list(p.map(process,t.itertuples())))
    result.to_csv(D/'h01_water.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    print(result.agg(['min','median','max']).round(4).to_string(),round(time.monotonic()-s,1))
    # Deliberately over-permissive second-site estimates: same required speed as
    # the H01 path, clipped to the wide bracket, and the unchanged 1493 m/s model.
    a=prepare()
    audio(a,t)
    bank=shf.Bank()
    subset=a.iloc[t.idx.to_numpy()].copy()
    r=[]
    for sn,m in w.index(subset.x.values,subset.y.values).items():
        for k,c in [('wide',np.clip(t.cfit.values,1430.,1570.)),('middle',1493.)]:
            tau=subset.emit.values+m/c
            ok,j,cycle,col=bank.cols(tau,sn)
            row=dict(sn=sn,mode=k,n=len(ok),usable=int(ok.sum()),earliest=tau.min(),latest=tau.max())
            if ok.any():
                w0=np.unique(np.c_[cycle[ok],col[ok]],axis=0)
                def score(h):return bank.data[j,w0[:,0]+h,w0[:,1],0].max()
                main=score(0);r0=np.array([score(h) for h in range(1,96-w0[:,0].max())])
                r0=r0[np.isfinite(r0)]
                row.update(distinct=len(w0),main=main,nref=len(r0),ge=int((r0>=main).sum()))
            r.append(row)
    pd.DataFrame(r).to_csv(D/'h01_other.csv',index=False,float_format='%.6f',lineterminator='\n')
    print(pd.DataFrame(r).round(2).to_string(index=False))
if __name__=='__main__':main()
