"""Regional Argo floats. Restrict every surface displacement to one cycle (timing code 703)."""
import pandas as pd,numpy as np
import requests,gzip,io,hashlib,time,sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from netCDF4 import Dataset,chartostring
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache'
A=CACHE/'argo'
A.mkdir(exist_ok=True,parents=True)
S3='https://argo-gdac-sandbox.s3.eu-west-3.amazonaws.com/pub/'
def fetch(url,p):
    if not p.exists():
        for i in range(4):
            try:
                r=requests.get(url,timeout=90)
                r.raise_for_status()
                assert len(r.content)>1000
                p.write_bytes(r.content)
                break
            except Exception:
                if i==3:raise
                time.sleep(2**i)
    return dict(source=url,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def index():
    sources=[]
    for kind in ['prof','traj']:
        k=f'ar_index_global_{kind}.txt.gz';p=CACHE/k
        sources.append(fetch(S3+'idx/'+k,p))
        if kind=='prof':
            with gzip.open(p,'rb') as a:
                f=pd.read_csv(io.BytesIO(b''.join(k for k in a if b',201403' in k or b'file,date,' in k)))
            f=f.query('82<longitude<104 and -45<latitude<-25 and 20140301000000<=date<20140401000000').copy()
            f['uid']=f.file.str.split('/').str[1]
            f['date']=f.date.astype('int64')
            f.to_csv(ROOT/'argo_profiles.csv',index=False)
        else:g=pd.read_csv(p,comment='#')
    valid=g.file.str.split('/').str[1].isin(f.uid)&g.file.str.contains('_[DR]traj.nc')
    return sources,g[valid].file.tolist()
def download():
    sources,files=index()
    def one(name):return fetch(S3+'dac/'+name,A/Path(name).name)
    with ThreadPoolExecutor(4) as pool:
        sources.extend(pool.map(one,files))
    pd.DataFrame(sources).to_csv(ROOT/'argo_sources.csv',index=False)
    print('files',len(sources),'bytes',sum(k['bytes'] for k in sources))
if __name__=='__main__':download()
