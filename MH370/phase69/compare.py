"""Local overlap of conditionally allowed state sets. No weights per candidate."""
from pathlib import Path
import numpy as np,pandas as pd
from pyproj import Geod
P69=Path(__file__).resolve().parent
G=Geod(ellps='WGS84')
KT=1852/3600
def compute(a,b):
    best=[];count=[]
    for budget in [6,10,20,1000000]:
        d=b[(b.flag==0)&(b.score<=budget)&b.y.between(-40,-34)]
        # Very large sets are handled in blocks. The true WGS84 distance is used in the objective.
        opts=['distance','mixed']
        counts=np.zeros((3,len(a)),int)
        minima={k:np.full(len(a),np.inf) for k in opts}
        cases={k:np.full(len(a),-1,dtype=np.int64) for k in opts}
        for j in range(0,len(d),1200):
            q=d.iloc[j:j+1200]
            dist=G.inv(*[v.ravel() for v in np.broadcast_arrays(a.x11.to_numpy()[:,None],a.y11.to_numpy()[:,None],
                 q.x.to_numpy()[None,:],q.y.to_numpy()[None,:])])[2].reshape(len(a),len(q))/1000.
            da=abs((q.hdg.to_numpy()[None,:]-a.a11.to_numpy()[:,None]+180)%360-180)
            dv=abs(q.kt.to_numpy()[None,:]-225/KT)
            dz=abs(q.km.to_numpy()[None,:]-12.192)
            mixed=np.maximum(np.maximum(dist/10,da/10),np.maximum(dv/20,dz/.5))
            counts[0]+=(dist<=10).sum(1)
            counts[1]+=(mixed<=1).sum(1)
            counts[2]+=(mixed<=2).sum(1)
            for key,x in zip(opts,[dist,mixed]):
                vals=x.min(1)
                idx=vals<minima[key]
                cases[key][idx]=q.index.to_numpy()[x.argmin(1)[idx]]
                minima[key][idx]=vals[idx]
        for key in opts:
            c=b.loc[cases[key]].reset_index(drop=True)
            assert (abs(c.y.to_numpy()-a.y11.to_numpy())<2.7).all()
            t=a[['id','x','y','x11','y11','a11']].copy().reset_index(drop=True)
            for k in c:t['orig_'+k]=c[k]
            t['criterion']=key;t['budget']=budget;t['metric']=minima[key]
            t['dkm']=G.inv(t.x11,t.y11,c.x,c.y)[2]/1000
            t['daz']=(c.hdg-t.a11+180)%360-180
            t['dkt']=c.kt-225/KT;t['dh']=c.km-12.192
            for i,k in enumerate(['location','within1','within2']):t[k]=counts[i]
            best.append(t)
            count.append(dict(budget=budget,criterion=key,queries=len(a),tried=len(d),nearest=t.dkm.min(),
                   median=t.dkm.median(),far=t.dkm.max(),median_abs_heading=t.daz.abs().median(),median_abs_kt=t.dkt.abs().median(),
                   median_abs_height=t.dh.abs().median(),mixed_min=minima[key].min(),near=(counts[0]>0).sum(),
                   narrow=(counts[1]>0).sum(),broad=(counts[2]>0).sum()))
        print(budget,len(d),flush=True)
    return pd.concat(best,ignore_index=True),pd.DataFrame(count)
def run():
    a=pd.read_csv(P69.parent/'phase68'/'trials.csv.gz').query("config=='shaped'").reset_index(drop=True)
    b=pd.read_csv(P69/'replay.csv.gz')
    t,c=compute(a,b)
    c.to_csv(P69/'checks.csv',index=False,float_format='%.8f')
    t.to_csv(P69/'near.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    print(c.round(3).to_string(index=False))
if __name__=='__main__':run()
