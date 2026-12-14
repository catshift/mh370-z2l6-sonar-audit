"""Obtain the specific public image tiles listed in the CC BY peer manifest, never execute peer code."""
from source import *
import re,json
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlsplit
URL='https://mh370-tiles.ausseabed.gov.au/MH370_Phase2_5m_WGS84/'
CAPTION='https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/'
CACHE=HERE/'.cache'
CACHE.mkdir(exist_ok=True)
def listed():
    return json.loads(entries()['data/manifest.json'])['files']
def tiles():
    for r in listed():
        name=r['path'].rsplit('/',1)[-1]
        if re.fullmatch(r'L9R[0-9]{3}C[0-9]{3}\.png',name):yield name,r
def fetch(one):
    name,r=one
    d=CACHE/name
    from time import sleep
    if not d.is_file():
        for t in range(3):
            try:
                b=a.requests.get(URL+name,timeout=20);b.raise_for_status()
                assert b.content.startswith(b'\x89PNG') and len(b.content)<500000
                d.write_bytes(b.content)
                break
            except (AssertionError,OSError):
                if t==2:raise
                sleep(1+t)
    h=hashlib.sha256(d.read_bytes()).hexdigest()
    return dict(name=name,bytes=d.stat().st_size,sha256=h,match=h==r['sha256'])
if __name__=='__main__':
    for page,url in [('caption',CAPTION),('log','https://mh370map.com/news/search-log'),('track','https://www.mh370-caption.net/')]:
        if not (CACHE/(page+'.html')).exists() or 'refresh' in sys.argv:
            r=a.requests.get(url,timeout=30)
            if r.ok:(CACHE/(page+'.html')).write_bytes(r.content)
            print(page,r.status_code,len(r.content),flush=True)
    with ThreadPoolExecutor(5) as pool:
        rows=[]
        for r in pool.map(fetch,tiles()):
            rows.append(r)
            if len(rows)%50==0:print('tiles',len(rows),flush=True)
    f=a.pd.DataFrame(rows)
    f.to_csv(HERE/'tiles.csv',index=False)
    print(f.match.value_counts())
