"""Optimistic thermal mixtures and sector-held-out checks with the recorded M15 controls."""
from pathlib import Path
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parent
def B(w,k):
    return 1.191042972e8/w**5/np.expm1(14387.76877/(w*k))
def T(w,r):
    return 14387.76877/w/np.log1p(1.191042972e8/w**5/r)
def out(data,fn):
    pd.DataFrame(data).to_csv(P/fn,index=False,float_format='%.11g')
def main():
    c=pd.read_csv(P/'control.csv.gz')
    t=pd.read_csv(P/'lights.csv').query('target').iloc[0]
    a=c[c.keep].copy()
    m=a[(a.bg-t.bg).abs()<=.08]
    tails=[]
    for sample,q in [('all',c),('clear',a),('similar',m)]:
        for v in ('delta','upper','lower','wide','distinct'):
            u=q[v]
            tails.append(dict(sample=sample,value=v,n=len(q),event=t[v],lo=(u<=t[v]).sum(),hi=(u>=t[v]).sum(),
              p05=u.quantile(.05),p50=u.median(),p95=u.quantile(.95)))
    out(tails,'tails.csv')
    # Same spectral radiance units as SVM15. Single-wavelength approximation.
    entries=[]
    for name,w in (('M15',10.763),('M12',3.7),('M12b',3.75)):
        for footprint in (562500,900000,1200000):
            for temp,area in [(245,300),(245,600),(400,10),(500,10),(627,.5),(627,1),(627,2),(627,5),(627,10),(627,50),(627,100),(627,150),(627,300),(800,5)]:
                r=(B(w,temp)-B(w,297))*area/footprint
                entries.append(dict(band=name,w=w,footprint=footprint,temp=temp,area=area,delta=r,dt=T(w,B(w,297)+r)-297))
    out(entries,'planck.csv')
    # Same threshold for every injection in a sector. Exclude adjacent sectors in training.
    d=a.delta.values;u=a.upper.values;lo=a.lower.values
    z=a.sector.values
    records=[];detail=[];limits=[]
    for k in ('upper','lower','delta','cool'):
        sign=-1 if k in ('lower','cool') else 1
        vals=dict(upper=u,lower=-lo,delta=d,cool=-d)[k]
        cut=np.empty(len(d))
        for i in range(12):
            train=np.minimum(abs(z-i),12-abs(z-i))>=2
            test=z==i
            cut[test]=np.quantile(vals[train],.95)
            detail.append(dict(value=k,sector=i,train=train.sum(),n=test.sum(),q95=cut[test][0],
                               n_background=(vals[test]>cut[test]).sum()))
        assert np.isfinite(cut).all()
        # Signal concentrated in the preselected detector. When maximising
        # over a disk, all other detector values are left unchanged.
        need=np.where(vals>cut,0,cut-sign*d)
        for temp in ([245] if sign<0 else [627]):
            for area in ([0,300,600,2000,4000,8000] if sign<0 else [0,.5,1,2,5,10,20,50,100,150,300,600]):
                fac=sign*(B(10.763,temp)-B(10.763,297))/562500
                x=np.maximum(vals,sign*d+area*fac)
                n=int((x>cut).sum())
                records.append(dict(value=k,temp=temp,area=area,n=len(d),hits=n,fraction=n/len(d)))
            limits.append(dict(value=k,temp=temp,half_m2=np.median(need)/fac,p90_m2=np.quantile(need,.90)/fac))
    out(detail,'folds.csv');out(records,'recover.csv');out(limits,'limits.csv')
    print(pd.DataFrame(tails).query("sample=='clear'").to_string(index=False))
    print(pd.DataFrame(limits).to_string(index=False))
    print(pd.DataFrame(records).query('area in [0,10,600]')[['value','area','hits','fraction']].to_string(index=False))
if __name__=='__main__':main()
