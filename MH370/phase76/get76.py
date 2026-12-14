"""Small separate masked GMRT requests for the archived score leaders and two comparison sites."""
from pathlib import Path
from urllib.parse import urlencode
import requests,hashlib,pandas as pd,netCDF4 as nc,time
P76=Path(__file__).resolve().parent;C76=P76/'.cache';C76.mkdir(exist_ok=True)
URL='https://www.gmrt.org/services/GridServer?'
def run():
    d=pd.read_csv(P76.parent/'phase74'/'detail.csv').query("group=='cell' and rank in [1,2,3,4,6,7,8]")
    results=[]
    for t in d.itertuples():
        p=C76/f't{t.rank:02d}.nc'
        url=URL+urlencode(dict(west=round(t.west-.04,4),south=round(t.south-.04,4),
                  east=round(t.east+.04,4),north=round(t.north+.04,4),layer='topo-mask',format='coards',resolution='max'))
        if not p.exists():
            for i in range(3):
                try:
                    r=requests.get(url,timeout=36);r.raise_for_status()
                    assert r.content[:3]==b'CDF' or b'HDF' in r.content[:5]
                    p.write_bytes(r.content);break
                except Exception:
                    if i==2:raise
                    time.sleep(1)
        with nc.Dataset(str(p)) as f:
            x,y=f['lon'][:],f['lat'][:]
            results.append(dict(id=t.rank,url=url,sha=hashlib.sha256(p.read_bytes()).hexdigest(),cols=len(x),rows=len(y),
             dx=x[1]-x[0],dy=y[1]-y[0],count=f['altitude'][:].count()))
            print(results[-1],flush=True)
    pd.DataFrame(results).to_csv(P76/'gmrt.csv',index=False)
if __name__=='__main__':run()
