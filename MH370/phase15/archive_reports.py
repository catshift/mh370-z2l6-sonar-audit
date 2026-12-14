"""Malaysia MOT 2018 underwater search updates. Raw snapshots remain in ignored cache.
The source index contains the exact dates and replay locations for reproducibility.
"""
from pathlib import Path
import requests,pymupdf,hashlib,json,base64,io
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
from PIL import Image
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
INDEX='https://web.archive.org/cdx/search/cdx?url=mh370.gov.my/en/mh370-underwater-search-2018%2A&output=json&filter=statuscode%3A200&collapse=urlkey'
def sources():
    if (ROOT/'sources.csv').exists():return pd.read_csv(ROOT/'sources.csv').to_dict('records')
    f=CACHE/'archive.json'
    if not f.is_file():
        r=requests.get(INDEX,timeout=100)
        r.raise_for_status();f.write_bytes(r.content)
    nlist=[109,111,113,115,117,119,127,128,131,132,134,136,139,140,144,146,148,150]
    d=[]
    for k,t,u,m,c,h,l in json.loads(f.read_bytes())[1:]:
        if 'english-version' not in u or m!='application/pdf':continue
        j=int(u.split('download=')[1].split(':')[0])
        if j in nlist and ('&start=' not in u or j==128):
            d.append(dict(n=nlist.index(j)+1,id=j,url='https://web.archive.org/web/'+t+'id_/'+u,sha1_b32=h))
    assert len(d)==18
    return d
def get(x):
    p=CACHE/f"u{x['n']}.pdf"
    if not p.exists():
        for i in range(3):
            try:
                r=requests.get(x['url'],timeout=75)
                r.raise_for_status()
                assert r.content.startswith(b'%PDF-') and len(r.content)<4_000_000
                p.write_bytes(r.content)
                break
            except Exception as e:
                if i==2:raise
    b=p.read_bytes()
    assert base64.b32encode(hashlib.sha1(b).digest()).decode()==x['sha1_b32'],x['n']
    sha=hashlib.sha256(b).hexdigest()
    if 'sha256' in x:assert x['sha256']==sha
    return {**x,'sha256':sha}
def catalog():
    ids=sources()
    with ThreadPoolExecutor(3) as pool:d=list(pool.map(get,ids))
    a=pd.DataFrame(d).sort_values('n')
    a.to_csv(ROOT/'sources.csv',index=False)
    out=[]
    for j in a.n:
        f=pymupdf.open(CACHE/f'u{j}.pdf')
        pages=[]
        for i,p in enumerate(f):
            pages.append(' '.join(p.get_text().split()))
            for x in p.get_images():
                rec=f.extract_image(x[0])
                item=dict(n=j,page=i+1,xref=x[0],w=x[2],h=x[3],ext=rec['ext'],sha=hashlib.sha256(rec['image']).hexdigest())
                out.append(item)
                (CACHE/f'u{j}_{x[0]}.{rec["ext"]}').write_bytes(rec['image'])
        (CACHE/f'u{j}.txt').write_text('\n'.join(pages),encoding='utf8')
        f.close()
    q=pd.DataFrame(out)
    q.to_csv(ROOT/'panels.csv',index=False)
    for k,g in q.groupby('n'):
        print(k,' '.join(f'p{a.page}.{a.xref}:{a.w}x{a.h}'for a in g.itertuples()if a.w>=340),flush=True)
if __name__=='__main__':catalog()
