"""Fetch open Zenodo artefacts and inspect in memory without evaluating upstream code."""
from pathlib import Path
import zipfile,hashlib,io,tarfile,json,sys,requests,time
import pandas as pd
P72=Path(__file__).resolve().parent
C72=P72/'.cache';C72.mkdir(exist_ok=True)
REG=pd.read_csv(P72/'snapshots.csv',dtype=str,keep_default_na=False).set_index('key')
def fetch(url,f):
    if f.exists():return f.read_bytes()
    for _ in range(3):
        try:
            r=requests.get(url,timeout=(10,60));r.raise_for_status()
            assert len(r.content)<60000000
            f.write_bytes(r.content)
            return r.content
        except Exception:
            if _==2:raise
            time.sleep(1)
def files(i):
    z=REG.loc[str(i)].zenodo
    assert z.isdigit()
    meta=json.loads(fetch('https://zenodo.org/api/records/'+z,C72/(z+'.json')))
    assert str(meta['id'])==z
    for j,f in enumerate(meta['files']):
        url=f['links']['self']
        assert url.startswith('https://zenodo.org/api/records/'+z+'/files/') and f['size']<50000000
        b=fetch(url,C72/(z+'.'+str(j)+'.bin'))
        assert len(b)==f['size'] and 'md5:'+hashlib.md5(b).hexdigest()==f['checksum']
        yield b,dict(key=i,zenodo=z,url=url,source=f['key'],bytes=len(b),md5=f['checksum'][4:],
                    sha256=hashlib.sha256(b).hexdigest(),license=meta['metadata'].get('license',{}).get('id',''))
def members(i):
    for b,meta in files(i):
        if zipfile.is_zipfile(io.BytesIO(b)):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                assert sum(u.file_size for u in z.infolist())<100000000
                for u in z.infolist():
                    if not u.is_dir():yield u.filename,z.read(u)
        elif b.startswith(b'\x1f\x8b'):
            with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as z:
                assert sum(u.size for u in z.getmembers())<100000000
                for u in z.getmembers():
                    if u.isfile():yield u.name,z.extractfile(u).read()
def entry(i,name):
    results=[b for k,b in members(i) if k==name or k.endswith('/'+name)]
    assert len(results)==1,(i,name,len(results))
    return results[0]
def listing(i):
    t=[d for b,d in files(i)]
    m=[dict(key=i,path=n,size=len(b),sha256=hashlib.sha256(b).hexdigest()) for n,b in members(i)]
    print(i,len(m),[(d['source'],d['bytes']) for d in t],flush=True)
    pd.DataFrame(t).to_csv(P72/f'record{i}.csv',index=False)
    pd.DataFrame(m).to_csv(P72/f'files{i}.csv',index=False)
if __name__=='__main__':
    for i in sys.argv[1:] or ['9','22','38','17','10']:
        try:listing(i)
        except Exception as e:print(i,type(e).__name__,str(e)[:110],flush=True)
