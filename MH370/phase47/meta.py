"""Preview swath metadata before considering image data."""
from ois import *
import json,hashlib
DAYS=['20140302','20140306','20140307','20140308']
def inventory(d):
    prefix='F152014/F15'+d
    return ar.ls(ar.WB,prefix,'listF15' if d=='20140307' else d)
def fetch_meta():
    if not (ar.CACHE/'index.xml').exists():index()
    names={}
    for day in DAYS:
        for k,n in inventory(day):
            h=int(k[19:21])
            if day=='20140308' and h>3:continue
            if day!='20140308' and h<12:continue
            names[k]=n
    def read(k):
        if not k.endswith('.json'):return ''
        p=ar.fetch(ar.WB+k,k,1_000_000)
        return hashlib.sha256(p.read_bytes()).hexdigest()
    with ar.ThreadPoolExecutor(3) as pool:
        dig=list(pool.map(read,names))
    d=pd.DataFrame(dict(key=names.keys(),size=names.values(),sha256=dig))
    d.to_csv(HERE/'granules.csv',index=False)
    return d
if __name__=='__main__':
    d=fetch_meta()
    print((ar.CACHE/'F152014/F15201403071825.night.OIS.vis.co.json').read_text()[:1400])
