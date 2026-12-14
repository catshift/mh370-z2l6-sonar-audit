"""Timing sensitivity to replacing a line through WA with a single-coast-constraint distance.
This is a deliberately short surrogate, not an acoustic ray-tracing solution.
"""
from signals_match import *
from extended_match import E
def main():
    d=pd.read_csv(E/'profiles.csv.gz').query("dataset=='full'").reset_index(drop=True)
    b=pd.read_csv(E/'diversion.csv.gz')
    assert np.array_equal(b.idx,np.arange(len(d)))
    assert abs(b.emit-d.emit).max()<1.e-5
    ds=w.index(d.x.to_numpy(),d.y.to_numpy())
    keep=d['t']==2434
    bank=shf.Bank()
    out=[]
    # Use Portland 3275 only, Perth 3376 only, both with the same c.
    cases=[('direct',ds[3275]),('coast',b.via_m.to_numpy())]
    for cap in [10,20]:
        for k,dist in cases:
            for c in [1486.,1493.,1500.]:
                for h01 in ['interval','common']:
                    mask=keep&d.score.le(cap)
                    if h01=='common':mask&=abs(d.emit+d.distance/c-d.t)<=5.
                    q=d.loc[mask]
                    row=dict(cap=cap,path=k,speed=c,anchor=h01,n=len(q))
                    rt=[[(sn,c,q.emit.values+u[mask]/c)] for sn,u in [(3376,ds[3376]),(3275,dist)]]
                    z=shf.collect(bank,rt);row['n_both']=len(z)
                    if len(z):
                        z=z[np.unique(z[:,1:7],axis=0,return_index=True)[1]]
                        def scores(shift):
                            v,u=shf.matrix(bank,z,shift)
                            return v[:,0],u[:,0],np.minimum(v[:,0],u[:,0])
                        pst,pow,lo=scores(0)
                        assert np.isfinite(lo).all()
                        key=lo.argmax();port=pow.argmax()
                        ref=np.array([scores(t)[2].max() for t in sorted(set(shf.valid(bank,z,0))&set(shf.valid(bank,z,1)))])
                        row.update(windows=len(z),best=lo[key],tperth=z[key,7],tport=z[key,8],same_perth=pst[port],port=pow[port],ge=int((ref>=lo[key]).sum()),nref=len(ref))
                    out.append(row)
    m=pd.DataFrame(out)
    m.to_csv(E/'diverted.csv',index=False,lineterminator='\n',float_format='%.6f')
    print(m.query("cap==20 and path=='coast'")[['speed','anchor','n','n_both','best','port','same_perth','ge','nref']].round(3))
    # Allow all scans to choose c and path together, then transfer the whole search to matched backgrounds.
    allrows=[]
    for c in [1486.,1493.,1500.]:
        i=keep & (abs(d.emit+d.distance/c-d.t)<=5.)
        q=d.loc[i]
        for k,dist in cases:
            rt=[[(sn,c,q.emit.values+u[i]/c)] for sn,u in [(3376,ds[3376]),(3275,dist)]]
            z=shf.collect(bank,rt)
            if len(z):allrows.append(z)
    z=np.concatenate(allrows)
    z=z[np.unique(z[:,1:7],axis=0,return_index=True)[1]]
    ref=[0]+sorted(set(shf.valid(bank,z,0))&set(shf.valid(bank,z,1)))
    res=pd.DataFrame([dict(move=h,n=len(z),weak=max(scores(h)[2]),port=max(scores(h)[1])) for h in ref])
    res.to_csv(E/'diverted_controls.csv',index=False,lineterminator='\n',float_format='%.6f')
    print(res.iloc[0].to_dict(),len(res)-1,(res.iloc[1:][['weak','port']]>=res.iloc[0][['weak','port']]).sum().to_dict())
if __name__=='__main__':main()
