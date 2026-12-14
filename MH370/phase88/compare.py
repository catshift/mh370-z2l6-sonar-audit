"""Keep the first-stage parameter grid, change only the second BTO criterion."""
from pathlib import Path
import sys
P88=Path(__file__).resolve().parent
sys.path.insert(0,str(P88.parent/'phase61'))
import inversion as ip
import bridge as br
import numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
def primary(params,q):
    return np.maximum(np.abs(q['bt1']-18400.)/62.,np.abs(q['bt2']-18380.)/43.)
def run():
    g=pd.read_csv(P88.parent/'phase82'/'index.csv')
    p=pd.DataFrame(dict(id=g.id,lon=g.x,south=-g.y,block=g.block))
    prev=ip.subjects().query("source in ['kept','control']")
    q=br.targets().query("id in ['B0007','B0010','B0014','B0025','B0070']")
    a=pd.concat([p,prev[['id','lon','south']],q[['id','lon','south']]],ignore_index=True)
    assert a.id.is_unique
    out=[]
    for key,rule in [('both',br.maskcalc),('primary',primary)]:
        br.maskcalc=rule
        with ThreadPoolExecutor(4) as pool:
            for rows in pool.map(br.testsite,a.itertuples(index=False)):
                out.extend([dict(correction=key,**r) for r in rows])
    t=pd.DataFrame(out).merge(a,on='id')
    b=t.query("correction=='both'")
    h=t.query("correction=='primary'")
    for k in ['passed1','passed2']:
        assert np.all(h[k].values>=b[k].values)
    t.to_csv(P88/'direct.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    print(t[t.block.notna()].groupby(['correction','group'])[['passed1','passed2']].agg(lambda x:(x>0).sum()))
    print(h.query("group=='south11'").nsmallest(6,'best')[['id','best','az','v0','h0','bt1','bt2']])
if __name__=='__main__':run()
