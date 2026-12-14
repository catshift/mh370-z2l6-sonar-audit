"""Access GA public feature layers. GeoServer responses can include a dynamic timeStamp."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase33'))
from tiles import listed
import archives as q
from hashlib import sha256
import pandas as pd
import json
from urllib.parse import urlencode
CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
def layers():
    names=[s.text for s in q.ET.fromstring(q.get('wfs')).iter() if s.tag.split('}')[-1]=='Name' and 'mh370' in s.text.lower()]
    for r in listed():
        k=r['path'].rsplit('/',1)[-1]
        if not k.endswith('.geojson'):continue
        sub=k.split('_')[-1].split('.')[0]
        title=next(s for s in names if sub in s.lower().replace('_',''))
        assert title.startswith('ausseabed:') and len(title)<120
        yield k,r,q.GEO+'ows?'+urlencode(dict(service='WFS',version='2.0.0',request='GetFeature',typeNames=title,outputFormat='application/json',srsName='EPSG:4326'))
def run():
    rows=[]
    for key,r,url in layers():
        out=CACHE/key
        if not out.exists():
            res=q.requests.get(url,timeout=70);res.raise_for_status()
            assert len(res.content)<25_000_000
            json.loads(res.content)
            out.write_bytes(res.content)
        blob=out.read_bytes();d=json.loads(blob)
        h=sha256(blob).hexdigest();g=sha256(json.dumps([v['geometry'] for v in d['features']],sort_keys=True,separators=(',',':')).encode()).hexdigest()
        print(key,len(blob),r['bytes'],len(d['features']),h==r['sha256'],d.get('timeStamp'),flush=True)
        rows.append(dict(file=key,url=url,hash=h,size=len(blob),features=len(d['features']),geometry=g,peer_bytes=r['bytes'],same=h==r['sha256']))
    pd.DataFrame(rows).to_csv(HERE/'wfs.csv',index=False)
if __name__=='__main__':run()
