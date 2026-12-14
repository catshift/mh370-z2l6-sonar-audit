"""Same-pipeline target and alternate-night base rates. No raw NASA granule required."""
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
def run():
    a=pd.read_csv(P/'targetA.csv').iloc[0]
    from datetime import datetime,timedelta
    utc=datetime(1993,1,1)+timedelta(seconds=a.scan_tai93_s-(35-27))
    print('scan start, not exposure',utc)
    assert utc.strftime('%Y-%m-%d %H:%M:%S')=='2014-03-07 18:55:37'
    c=pd.read_csv(P/'same.csv')
    h=pd.read_csv(P/'peaks.csv')
    nights=pd.read_csv(P/'nights.csv').set_index('day')
    b=h[(h.day==66)&h.lat.eq(a.lat)&h.lon.eq(a.lon)]
    assert len(b)==1 and h.snr.min()>=8
    b=b.iloc[0]
    m=c.VNP02.to_numpy()-a.bg_mu_nw
    assert abs(m.sum()-a.excess_3x3_nw)<1e-6
    assert abs(m[4]/a.bg_sig_nw-a.snr)<1e-6
    assert abs(1-m[4]/m.sum()-a.f_wing_raw)<1e-6
    assert abs(b.excess_nw/nights.loc[66,'noise_sig_nw']-b.snr)<1e-6
    assert np.max(np.abs(1-h.excess_nw/h.sum3_nw-h.f_wing))<1e-6
    z=c.WB.to_numpy()
    delta=c.VNP02-z
    print('NASA - WB',delta.min(),delta.mean(),delta.max(),'R',np.corrcoef(z,m)[0,1],
           'R excluding primary',np.corrcoef(np.delete(z,4),np.delete(m,4))[0,1])
    print('SNR A, B  / fraction A, B',a.snr,b.snr,a.f_wing_raw,b.f_wing)
    gate=(h.f_wing>=.12)&(h.max_nbr4_snr>=2.2)
    tests=dict(old_raw=h.snr>=a.snr,old_shape=(h.snr>=a.snr)&gate,
       uniform_raw=h.snr>=b.snr,uniform_shape=(h.snr>=b.snr)&gate,
       neighbour=(h.snr>=b.snr)&(h.max_nbr4_snr>=2.2),
       matched=(h.snr>=b.snr)&(h.max_nbr4_snr>=b.max_nbr4_snr)&(h.f_wing>=b.f_wing),
       excess=h.excess_nw>=b.excess_nw)
    d=nights.drop(index=66)
    areas=d.corridor_area_km2.to_numpy()
    ids=np.random.default_rng(877301).integers(0,len(d),size=(50000,len(d)))
    rows=[]
    for tag,hit in tests.items():
        nights[tag]=hit.groupby(h.day).sum().reindex(nights.index,fill_value=0)
        counts=nights.loc[d.index,tag].to_numpy()
        lam=counts.sum()/areas.sum()
        boot=counts[ids].sum(axis=1)/areas[ids].sum(axis=1)
        for region in [4110,20570,75000]:
            p=-np.expm1(-lam*region)
            lo,hi=np.quantile(-np.expm1(-boot*region),[.025,.975])
            rows.append(dict(rule=tag,includes_target=int(hit.loc[b.name]),area=region,
                  n=counts.sum(),nights=(counts>0).sum(),density10k=lam*10000,
                  p=p,relo=lo,rehi=hi,on_event=nights.loc[66,tag]))
    out=pd.DataFrame(rows)
    assert out.n.iloc[0]==156 and out.n.iloc[3]==92
    assert np.isclose(out.p.iloc[3],.12557456822622404)
    print(out.round(5).to_string(index=False))
    out.to_csv(P/'rates.csv',index=False,float_format='%.9f')
    nights.to_csv(P/'counts.csv',float_format='%.9f')
if __name__=='__main__':run()
