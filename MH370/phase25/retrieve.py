"""NOAA monthly archive of individual observations in native IMMA1 format."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys,requests,time,gzip,hashlib,json
D=Path(__file__).resolve().parent
CACHE=D/'.cache';CACHE.mkdir(exist_ok=True)
BASE='https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/'
NAME='IMMA1_R3.1.0_2014-03.gz'
SIZE=115259080
OUT=CACHE/NAME
def download():
    if not OUT.exists():
        block=4<<20
        def request(i):
            j=min(i+block,SIZE)-1
            for e in range(4):
                try:
                    with requests.get(BASE+NAME,headers={'Range':f'bytes={i}-{j}','Accept-Encoding':'identity'},
                            stream=True,timeout=(20,100)) as r:
                        r.raise_for_status()
                        if r.status_code==200 and i==0:
                            data=r.raw.read(SIZE+1,decode_content=False)
                            assert len(data)==SIZE
                            return data
                        assert r.status_code==206 and r.headers['Content-Range']==f'bytes {i}-{j}/{SIZE}'
                        data=r.raw.read(decode_content=False)
                        assert len(data)==j-i+1
                        return data
                except Exception:
                    if e==3:raise
                    time.sleep(1+2*e)
        first=request(0)
        tmp=OUT.with_suffix('.part')
        with tmp.open('wb') as f:
            f.write(first)
            if len(first)<SIZE:
                with ThreadPoolExecutor(3) as pool:
                    for x in pool.map(request,range(block,SIZE,block)):f.write(x)
        assert tmp.stat().st_size==SIZE
        tmp.replace(OUT)
    with OUT.open('rb') as f:
        m=dict(url=BASE+NAME,bytes=OUT.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())
    print(m)
    with gzip.open(OUT,'rb') as f:
        for i in range(3):print(f.readline()[:220])
    (D/'source.json').write_text(json.dumps(m,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':download()
