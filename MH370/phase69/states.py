"""Replay without the last timing, at the actual time-11 call. No new route selection."""
from pathlib import Path
import sys
P69=Path(__file__).resolve().parent
sys.path.insert(0,str(P69.parent/'phase19'))
import replay as r
import numpy as np,pandas as pd
def run():
    a=r.data('last');b=a[a.family!='base'].copy()
    assert len(b)==46800 and r.cr.TS[5]==22259.928
    rows=[]
    for key,p in b.groupby(r.KEYS,sort=False):
        h=r.model(*key);S,M,q=r.unpack(p,h)
        u,bt,bf,z,t,l=r.cr.segment(S,M,h,q)
        out=p[['case','phase','stamp','fl','family','slow','mode','score','flag','slack','delay_0011','hz_0011']].copy()
        out['x']=u[:,5,0];out['y']=u[:,5,1];out['hdg']=r.no.track(u[:,5])
        out['kt']=u[:,5,7]/r.pr.KTS;out['km']=u[:,5,9]
        out['dt']=bt[:,5]-18040;out['df']=bf[:,5]-252
        rows.append(out)
    z=pd.concat(rows).sort_index()
    print(len(z),z.flag.value_counts(),abs(z.dt-z.delay_0011).max(),abs(z.df-z.hz_0011).max())
    assert len(z)==len(b) and abs(z.dt-z.delay_0011).max()<.001 and abs(z.df-z.hz_0011).max()<.001
    z.to_csv(P69/'replay.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
if __name__=='__main__':run()
