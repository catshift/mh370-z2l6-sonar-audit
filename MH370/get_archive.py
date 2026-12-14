"""Fetch large public reports in byte ranges with size checks and retries."""
import concurrent.futures as cf
from pathlib import Path
import requests, hashlib, time, sys
HOME=Path(__file__).resolve().parent
def archive(url,dest,chunk=262144,workers=3):
    dest=Path(dest)
    dest.parent.mkdir(exist_ok=True,parents=True)
    cache=dest.parent/(dest.name+'.parts')
    cache.mkdir(exist_ok=True)
    with requests.get(url,headers={'Range':'bytes=0-1023'},timeout=90,stream=True) as r:
        r.raise_for_status()
        if r.status_code==200:
            out=r.content
            dest.write_bytes(out)
            return
        assert r.status_code==206
        size=int(r.headers['Content-Range'].split('/')[-1])
    print(dest.name,size,flush=True)
    def get(i):
        j=min(i+chunk,size)-1
        p=cache/str(i)
        if p.exists() and p.stat().st_size==j-i+1:return p
        for k in range(6):
            try:
                a=requests.get(url,headers={'Range':f'bytes={i}-{j}'},timeout=90)
                assert a.status_code==206 and a.headers['Content-Range']==f'bytes {i}-{j}/{size}'
                assert len(a.content)==j-i+1
                p.write_bytes(a.content)
                print(dest.name,i,'ok',flush=True)
                return p
            except Exception as e:
                if k>=5:raise
                print('retry',type(e).__name__,i,k,flush=True)
                time.sleep(1+k*3)
    with cf.ThreadPoolExecutor(workers) as pool:
        files=list(pool.map(get,range(0,size,chunk)))
    tmp=dest.with_suffix('.partial')
    h=hashlib.sha256()
    with tmp.open('wb') as f:
        for p in files:
            b=p.read_bytes()
            f.write(b)
            h.update(b)
    assert tmp.stat().st_size==size
    tmp.replace(dest)
    print(dest.name,h.hexdigest(),flush=True)
if __name__=='__main__':
    archive(sys.argv[1],HOME/'tmp'/'pdfs'/sys.argv[2],*map(int,sys.argv[3:]))
