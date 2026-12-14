"""IMOS civil acoustic excerpts. Stream the public archives as immutable byte ranges.
No archive path is extracted or executed. Only use Python's ZipFile.read on named members.
"""
from pathlib import Path
import requests, time, concurrent.futures as cf, zipfile, hashlib,sys,os
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
SOURCE='https://imos-data.s3.ap-southeast-2.amazonaws.com/IMOS/ANMN/Acoustic/'
FILES={'MH370.zip':(566154736,'c0ef77992e763304658ba4c4469b087a-36'),
       'Portland_MH370.zip':(481482329,'5b6334d6a39267fe8f053e239188ed78-31')}
SIZE=8000000
HASHES={'MH370.zip':'00d0272042158cb8319fe5b3767abd0896ab36d8ff62e27917b2b678860f033a',
        'Portland_MH370.zip':'71696ef4f9f4d54dce777ccbbf581a9a44304ba4f49d394bb5b5bc010b0ff58b'}
def collect(args):
    name,j=args
    n,e=FILES[name]
    p=CACHE/(name+f'.{j:03d}')
    i=j*SIZE;last=min(n,i+SIZE)-1
    if p.exists() and p.stat().st_size==last+1-i:return p
    for trial in range(6):
        try:
            r=requests.get(SOURCE+name,headers={'Range':f'bytes={i}-{last}','If-Match':f'"{e}"'},timeout=75,stream=True)
            with r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers['ETag'].strip('"')==e
                assert r.headers['Content-Range']==f'bytes {i}-{last}/{n}'
                b=r.content
                assert len(b)==last+1-i
                p.write_bytes(b)
            return p
        except Exception as ex:
            if trial==5:raise
            print(name,j,trial,str(ex)[:120],flush=True)
            time.sleep(2.+trial)
def archives():
    for f in FILES:yield zipfile.ZipFile(CACHE/f)
def checksum(file):
    with file.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def download():
    start=time.monotonic()
    with cf.ThreadPoolExecutor(5) as pool:
        for name,(n,_) in FILES.items():
            p=CACHE/name
            if not p.exists():
                items=[(name,j) for j in range((n+SIZE-1)//SIZE)]
                parts=[]
                for path in pool.map(collect,items):
                    parts.append(path)
                    if len(parts)%10==0:print(name,len(parts),round(time.monotonic()-start,2),flush=True)
                with p.with_suffix('.part').open('wb') as out:
                    for path in parts:out.write(path.read_bytes())
                p.with_suffix('.part').replace(p)
            assert p.stat().st_size==n
            with zipfile.ZipFile(p) as z:
                assert z.testzip() is None
                assert checksum(p)==HASHES[name]
                print(name,len(z.infolist()),HASHES[name],flush=True)
            for j in range((n+SIZE-1)//SIZE):(CACHE/(name+f'.{j:03d}')).unlink(missing_ok=True)
if __name__=='__main__':download()
