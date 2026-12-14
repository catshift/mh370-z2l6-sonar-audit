"""Public World Bank / NOAA catalog and single-pass data, anonymous HTTPS GET only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import datetime as dt
import sys
import time
import xml.etree.ElementTree as ET
import re
import requests
import pandas as pd

HOME = Path(__file__).resolve().parent
CACHE = HOME / ".cache"
WB = "https://globalnightlight.s3.amazonaws.com/"
JPSS = "https://noaa-jpss.s3.amazonaws.com/"
ROOT = 'SNPP/VIIRS/SNPP_VIIRS_Day-Night-Band_SDR_SVDNB_Reprocessed_V2/'
def ranged(url, file, n, workers=3, block=8<<20):
    dst=CACHE/file
    if dst.exists() and dst.stat().st_size==n: return dst
    dst.parent.mkdir(exist_ok=True,parents=True)
    def piece(start):
        end=min(n,start+block)-1
        for i in range(5):
            try:
                with requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=(15,45),stream=True) as r:
                    r.raise_for_status()
                    assert r.status_code==206 and r.headers['Content-Range']==f'bytes {start}-{end}/{n}'
                    b=r.content
                    assert len(b)==end-start+1
                    return b
            except Exception:
                if i==4: raise
                time.sleep(1+i*2)
    tmp=dst.with_suffix(dst.suffix+'.chunk.part')
    with ThreadPoolExecutor(workers) as pool, tmp.open('wb') as f:
        for x in pool.map(piece,range(0,n,block)):
            f.write(x)
    assert tmp.stat().st_size==n
    tmp.replace(dst)
    print(file,n,flush=True)
    return dst
def fetch(url, file, limit=180_000_000, retries=3):
    dst = CACHE / file
    if dst.exists(): return dst
    dst.parent.mkdir(exist_ok=True, parents=True)
    for i in range(retries):
        try:
            with requests.get(url, stream=True, timeout=(15,60)) as resp:
                resp.raise_for_status()
                tmp = dst.with_suffix(dst.suffix+".part")
                n = 0
                with tmp.open("wb") as f:
                    for b in resp.iter_content(262144):
                        n += len(b)
                        if n > limit: raise ValueError("size guard")
                        f.write(b)
                if 'Content-Length' in resp.headers and not resp.headers.get('Content-Encoding'):
                    if int(resp.headers['Content-Length']) != n: raise IOError("short read")
                tmp.replace(dst)
                print(file,n,flush=True)
                return dst
        except Exception:
            if i==retries-1: raise
            time.sleep(1.5*(i+1))

def ls(base, prefix, name, delimiter=False):
    root = ET.parse(fetch(base+"?"+("delimiter=/&" if delimiter else "")+"prefix="+prefix,name+".xml",3_000_000))
    assert root.findtext('{*}IsTruncated')=='false'
    if delimiter:
        return [x.text for x in root.findall('.//{*}CommonPrefixes/{*}Prefix')]
    return [(x.findtext('{*}Key'),int(x.findtext('{*}Size'))) for x in root.findall('{*}Contents')]
def list_day(day='20140307',hr='18',product='SVDNB'):
    platform='npp_' if day[:4]>='2018' else ''
    return ls(WB,f"{platform}{day[:6]}/{product+'_' if product else ''}npp_d{day}_t{hr}",f"cat/{day}_{hr}_{product}")
def related(day,t,products=('SVDNB','GDTCN','')):
    keys={}
    for product in products:
        for key,n in list_day(day,t[:2],product):
            rng=re.search(r'_t(\d{7})_e(\d{7})_',key)
            if rng and rng[1]<=t+'0'<=rng[2]:
                keys[key]=n
    return keys
def obtain(day,t):
    keys=related(day,t)
    print(day,t,list(keys),flush=True)
    for key,n in keys.items():
        ranged(WB+key,key,n)
def check(source):
    if source=='tle':
        path=fetch('https://viirs.umd.edu/SNOs/NPP_traj/NPP_historical_tle.txt','NPP_historical_tle.txt',2_000_000)
        print([x for x in path.read_text().splitlines() if '   1406' in x][:12])
    elif source=='positive2': obtain('20140302','202802')
    elif source=='positive6': obtain('20140306','191008')
    elif source=='plates':
        for k in ('route','earlier-nights','sheet'):
            fetch(f'https://mh370map.com/img/claims/ulich-light-{k}.jpg','sources/'+k+'.jpg',10_000_000)
    elif source=='find':
        q = ls(JPSS,ROOT+'2014/','cat/j2014',True)
        print(q[:10])
        for j in range(4):
            if not q: break
            v=q[0]
            q=ls(JPSS,v,'cat/jsub'+str(j),True)
            print(q[:10])
            if not q:
                t=ls(JPSS,v,'cat/jleaf')
                print(len(t),t[:3],t[-1:], [x for x in t if 't185' in x[0]][:5])
                break
    elif source=='orbit':
        q = ls(JPSS,ROOT+'2014/03/07/','cat/j20140307')
        print('Noaa', len(q),q[:2], [x for x in q if 't185' in x[0]])
        if not q: print(ls(JPSS,ROOT,'cat/jroot',True))
    elif source.startswith('wb-'):
        for key,n in list_day(product=source[3:]):
            if '_t1854027_' in key:
                assert (ranged(WB+key,key,n) if n>100_000_000 else fetch(WB+key,key)).stat().st_size==n
    elif source=='jpss': print([s for s in ls(JPSS,'SNPP/VIIRS/','jpss',True) if 'DNB' in s])
    elif source=='worldbank': print(*list_day(),sep='\n')
    elif source=='cmr':
        url = ('https://cmr.earthdata.nasa.gov/search/granules.json?short_name=VNP02DNB&version=2'
               '&temporal=2014-03-07T18:55:00Z,2014-03-07T18:56:00Z')
        print(fetch(url,'cmr.json').read_text()[:3000])
def probe(x):
    try: check(x)
    except Exception as e: print(x,str(e)[:360],flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(probe,sys.argv[1:] or ['worldbank','cmr','jpss']))
