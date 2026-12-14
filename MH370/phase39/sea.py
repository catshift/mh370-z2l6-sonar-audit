"""Fetch the public CAWCR hindcast at hourly spacing for the particular comparison, and inventory metadata."""
from pathlib import Path
import sys,requests
from hashlib import sha256
import json
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent/'phase5'))
import subsets as s
CACHE=HOME/'.cache';CACHE.mkdir(exist_ok=True)
def route(key):
    url=s.WAVE+'201403.nc'
    if key=='meta':return url+'/dataset.xml'
    if key=='header':return url.replace('ncss/grid','dodsC')+'.das'
    if key=='report':return 'https://www.atsb.gov.au/sites/default/files/2024-02/mh370_csiro-ocean-drift-iiil.pdf'
    from datetime import date
    variables='hs,fp,dir,dp,spr,t01,t02,uuss,vuss,uwnd,vwnd' if key=='hour' else key
    if key=='partitions':
        variables=','.join(k+str(i) for i in range(4) for k in ['phs','ptp','plp','pdir','pspr','pws'])+',mssx,mssy'
    src=s.link(('wave',date(2014,3,23),date(2014,3,23),'sea'),(88,-37,94,-33))
    return src.replace('timeStride=6','timeStride=1').replace('var=uuss,vuss,uwnd,vwnd','var='+variables)
def one(k):
    url=route(k)
    path=CACHE/(k+'.body')
    if not path.exists():
        try:
            r=requests.get(url,timeout=(20,190))
            print(k,r.status_code,len(r.content),flush=True)
            if r.status_code!=200:print(r.text[:400]);return
            data=r.content
            if k=='report':assert data.startswith(b'%PDF-')
            elif k not in ['meta','header']:assert data.startswith(b'\x89HDF')
            path.write_bytes(data)
        except Exception as e:print(k,str(e)[:150],flush=True);return
    data=path.read_bytes()
    h=sha256(data).hexdigest()
    (HOME/('source_'+k+'.json')).write_text(json.dumps(dict(url=url,size=len(data),sha256=h),indent=2)+'\n')
    print(k,h,flush=True)
if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as exe:list(exe.map(one,sys.argv[1:]))
