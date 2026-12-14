"""Small, independently cropped, masked topography windows for every 5 km-separated leading external cluster."""
from pathlib import Path
import sys
P56=Path(__file__).resolve().parent
C56=P56/'.cache';C56.mkdir(exist_ok=True)
sys.path.insert(0,str(P56.parent/'phase52'))
from gmrt import a,args,URLG
import pandas as pd
def locations():
    t=pd.read_csv(P56/'ranking.csv')
    for b in t[t.group=='outside'].itertuples():
        yield f'X{b.rank:02d}',b.x,b.y
    for r in t[(t.group=='pilot')&(t['rank']<=5)].itertuples():
        yield f'Y{r.rank:02d}',r.x,r.y
    for r in pd.read_csv(P56.parent/'phase55'/'fine.csv').itertuples():
        if r.tag in ('Q01','Q03','Q05','T2'):yield r.tag,r.x,r.y
def inventory():
    return {k:URLG+'?'+a.urlencode(args(x-.04,y-.04,x+.04,y+.04)) for k,x,y in locations()}
if __name__=='__main__':
    a.LOC=P56;a.CACHE=C56
    a.harvest(inventory(),'grids',sys.argv[1:])
