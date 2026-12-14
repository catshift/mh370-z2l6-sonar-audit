"""Public EOG VIIRS Boat Detection archive, final products only. Do not authenticate."""
from pathlib import Path
import sys,re,requests,hashlib
from urllib.parse import urlparse
D=Path(__file__).resolve().parent
CACHE=D/'.cache'/'eog'
CACHE.mkdir(parents=True,exist_ok=True)
BASE='https://eogdata.mines.edu/wwwdata/viirs_products/'
PATHS=['vbd/v23-pub/','vbd-pub/v23/']
def probe(url,tag):
    dest=CACHE/tag
    if dest.exists():
        print(tag,'cached',dest.stat().st_size)
        return
    try:
        with requests.get(url,stream=True,allow_redirects=False,timeout=(15,60)) as r:
            redir=urlparse(r.headers.get('location',''))
            print(tag,r.status_code,r.headers.get('content-type'),redir.hostname,redir.path[:90],flush=True)
            if r.status_code==200:
                data=bytearray()
                for p in r.iter_content(8192):
                    data+=p
                    if len(data)>32_000_000:raise ValueError('large')
                print(len(data),repr(data[:110]),flush=True)
                if b'<html' in data[:800].lower() and b'Index of' not in data[:600]:return
                dest.write_bytes(data)
    except Exception as e:print(tag,'error',type(e).__name__,str(e)[:145])
if __name__=='__main__':
    for i,k in enumerate(PATHS):
        probe(BASE+k,f'{i}.html')
        probe(BASE+k+'idn/fnl/VBD_npp_d20140307_idn_noaa_ops_v23.csv',f'{i}_idn.csv')
