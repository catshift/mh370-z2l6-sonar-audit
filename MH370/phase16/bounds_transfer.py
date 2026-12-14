"""Stress time differences with the discrete 180 geometry variants of each Table 1 row."""
from windows import *
from intersections import *
def stress():
    p=usable(frames())
    d=pd.read_csv(ROOT.parent/'phase14/arc_tests.csv.gz')
    d=d[(d.source=='Table1')&d.c.eq(1500.)].copy()
    assert len(d)==19*180
    q=sites();out=[];joint={}
    records1=records()
    for sn in [3315,3376]:
        s=q.loc[sn]
        v=series(p,sn,'main')
        a=d.loc[d.range_km.notna()].copy()
        a['d2']=G.inv(a.lon,-a.s,np.full(len(a),s.lon),np.full(len(a),s.lat))[2]
        a['d1']=a.range_km*1000.
        for key,y in a.groupby('tag'):
            for limit in [1.,3.]:
                g=y[y.angle_shift.abs()<=limit]
                if not len(g):continue
                for name in ['same','separate']:
                    trials=np.array([g.t+g.d2/c1-g.d1/c2 for c1,c2 in itertools.product([1486.,1500.],repeat=2) if name=='separate' or c1==c2])
                    low=trials.min(0)-5.;high=trials.max(0)+5.
                    good=p[(p.sn==sn)&(p.t>=low.min())&(p.t<=high.max())]
                    time=good.t.to_numpy()
                    overlap=((time[:,None]>=low)&(time[:,None]<=high))
                    valid=good.iloc[np.flatnonzero(overlap.any(1))]
                    row=dict(tag=key,sn=sn,bearing=g.bearing.iloc[0],time=g.utc.iloc[0],limit=limit,rule=name,n=len(g),
                        hit=int(overlap.any(0).sum()),low=low.min(),high=high.max(),frames=len(valid))
                    if len(valid):
                        assert valid.seq.nunique()==1
                        peak=valid.loc[valid.local_main.idxmax()]
                        ref=v[valid.rel.to_numpy()].dropna().max(axis=1)
                        ref.index-=int(peak.seq)
                        cycle=int(round((peak.t-(300 if sn==3376 else 0))/900))
                        ref=ref[(ref.index>=0)&(ref.index+cycle<96)]
                        assert abs(ref[0]-peak.local_main)<1.e-6
                        row.update(peak=peak.t,seq=peak.seq,db=peak.local_main,ge=sum(ref[1:]>=ref[0]),control=len(ref)-1)
                        joint.setdefault((limit,name),[]).append(ref)
                    out.append(row)
    ref=[]
    for (lim,mode),v in joint.items():
        mx=pd.concat(v,axis=1).dropna().max(axis=1)
        ref.append(dict(limit=lim,rule=mode,n=len(v),maximum=mx[0],control=len(mx)-1,ge=sum(mx[1:]>=mx[0]),q50=np.median(mx[1:])))
    x=pd.DataFrame(out)
    x.to_csv(ROOT/'stress.csv',index=False,float_format='%.6f',lineterminator='\n')
    pd.DataFrame(ref).to_csv(ROOT/'stress_shift.csv',index=False,float_format='%.6f',lineterminator='\n')
    print(pd.DataFrame(ref).round(3).to_string(index=False))
    print(x[x.time.isin(['00:39:02','00:49:58'])&x.sn.eq(3376)][['time','rule','limit','n','hit','low','high','db','ge','control']].round(2).to_string(index=False))
if __name__=='__main__':stress()
