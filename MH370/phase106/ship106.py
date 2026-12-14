"""Distance to surface positions is a check on a proxy, never proof of clearance."""
import sys
from pathlib import Path
P106=Path(__file__).resolve().parent
sys.path.insert(0,str(P106.parent/'phase82'))
import later82 as m
import pandas as pd,numpy as np
from pyproj import Geod
REF='4512875f38c228ead938cd136d628bc79d229bc7'
def run(ref=REF):
    a=pd.read_csv(P106/'sites.csv').query('n==384')[['id','x','y']].reset_index(drop=True)
    m.newest(ref)
    z=m.compare(a)
    g=Geod(ellps='WGS84')
    for lab,legs in [('sc',[-1,-2,-3,-4]),('arm',[1,2,3,7]),('new',[7])]:
        s=pd.concat([m.tr.raw(j) for j in legs],ignore_index=True)
        for name,q in [('any',s),('slow',s[s.kts<5.])]:
            u=lab+'_'+name
            for k,t in a.iterrows():
                if not len(q):continue
                d=g.inv(q.lon,q.lat,np.full(len(q),t.x),np.full(len(q),t.y))[2]
                h=q.iloc[int(np.argmin(d))]
                z.loc[k,u+'_wgs']=min(d)/1.e3
                z.loc[k,u+'_v']=h.kts
                z.loc[k,u+'_date']=str(h.utc)
    z['sha']=ref
    z.to_csv(P106/'ship.csv',index=False,float_format='%.10g')
    print(z[['id','sc_any_wgs','sc_slow_wgs','arm_any_wgs','arm_slow_wgs','new_any_wgs','armada_published','sc_published','trace']].round(2).to_string(index=False))
if __name__=='__main__':run(*sys.argv[1:])
