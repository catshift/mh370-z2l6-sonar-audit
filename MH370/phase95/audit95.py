"""Post-stratify matched runs. Verify agreement with the previous injection implementation."""
from pathlib import Path
import sys
P95=Path(__file__).resolve().parent
sys.path.insert(0,str(P95.parent/'phase94'))
from audit94 import *
def main():
    a=pd.read_csv(P95/'results.csv.gz',dtype={'day':str})
    ref=pd.read_csv(P/'paired_48_5.5.csv.gz',dtype={'day':str}).query('src=="GA" and dest=="GA" and ns==4 and block<0')
    rows=[];comp=[];ranges=[]
    for model,g in a.groupby('model'):
        b=g[(g.test=='point')&(g.stations==4)]
        u=ref[ref.model==('original' if model=='orig' else model)]
        j=b.merge(u,on='k',validate='1:1')
        assert len(j)==len(b) and np.max(np.abs(j.c_x-j.c_y))<1.e-6
        for (name,n),q in g.groupby(['test','stations']):
            rows.append(dict(model=model,test=name,stations=n,**stats(q)))
            comp.append(dict(model=model,test=name,stations=n,**paired(b,q)))
    for name,g in a.query("stations==4 and model=='orig' and test in ['low','mid','high']").groupby('test'):
        for k in ['COCO','DGAR','AIS','NWAO']:
            r=dict(test=name,station=k)
            for m in ('duration','snr','v','bg'):
                q=g[k+'_'+m]
                for tag,z in [('p05',.05),('p50',.5),('p95',.95)]:r[m+'_'+tag]=q.quantile(z)
            ranges.append(r)
    print(to_csv(rows,'summary',P95).query('model=="orig"')[['test','stations','n','count','rate','med_km','med_abs_t']].round(3).to_string(index=False))
    print(to_csv(comp,'contrast',P95).query('model=="orig" and stations==4').round(3).to_string(index=False))
    print(to_csv(ranges,'scale',P95).query('test=="mid"').round(3).to_string(index=False))
if __name__=='__main__':main()
