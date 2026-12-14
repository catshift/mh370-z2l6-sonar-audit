"""Read-only public NOAA historical GDP Zarr. Reuse earlier raw chunks and metadata."""
from pathlib import Path
import sys,hashlib,concurrent.futures as cf
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase5'))
import drifters as d
CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
old_cache=d.C
d.C=CACHE
fields='id rowsize start_date end_date start_lat start_lon deploy_date deploy_lat deploy_lon drogue_lost_date location_type typedeath'.split()
blocks='time lon lat drogue_status'.split()
def jobs(k):
    a=d.meta[k+'/.zarray']
    for i in range((a['shape'][0]+a['chunks'][0]-1)//a['chunks'][0]):yield k,i
def find(k,n):
    paths=[p/f'{k}.{n}' for p in (d.OLD/'raw',old_cache,CACHE)]
    return next((p for p in paths if p.exists()),None)
def get(job,download=False):
    k,n=job
    src=find(*job)
    if src is None and download:
        d.get(job);src=find(*job)
    if src is None:raise FileNotFoundError(job)
    meta=d.meta[k+'/.zarray']
    a=np.frombuffer(d.numcodecs.get_codec(meta['compressor']).decode(src.read_bytes()),dtype=meta['dtype'])
    assert len(a)==meta['chunks'][0]
    return a[:min(len(a),meta['shape'][0]-n*len(a))]
def read(k):return np.concatenate([get(job) for job in jobs(k)])
def key(job):
    x=get(job,True)
    b=find(*job).read_bytes()
    return dict(field=job[0],index=job[1],size=len(b),n=len(x),sha256=hashlib.sha256(b).hexdigest())
def fetch(what,workers=4):
    kk={'meta':fields,'series':blocks,'errors':['err_lat','err_lon'],'types':['DrogueCenterDepth','FloatDiameter','DragAreaRatio','expno','typebuoy']}[what]
    queue=[j for k in kk for j in jobs(k)]
    print(what,len(queue),'missing',len([j for j in queue if find(*j) is None]),flush=True)
    with cf.ThreadPoolExecutor(workers) as pool:
        out=[]
        for i,w in enumerate(pool.map(key,queue)):
            if not i%80:print(i,w['field'],w['index'],flush=True)
            out.append(w)
    z=pd.DataFrame(out)
    z.to_csv(HERE/(what+'_files.csv'),index=False)
    print(z.groupby('field')[['size','n']].sum().to_string())
if __name__=='__main__':
    for k in sys.argv[1:]:fetch(k)
