"""Public Geoscience Australia ArcGIS feature layers. Cache only. Preserve checksums and provenance.
Original Commonwealth of Australia (Geoscience Australia) 2017 story map. See GA_LAYERS.md.
"""
from pathlib import Path
import json,hashlib,requests,re,html
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'phase8'/'.cache'
CACHE.mkdir(exist_ok=True,parents=True)
REST='https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/'
PORTAL='https://www.arcgis.com/sharing/rest/search?f=json&num=100&q=orgid%3AwfNKYeHsOyaFyPw3%20MH370'
CAP='https://www.mh370-caption.net/wp-content/uploads/Geoscience-Radar-Data-KL-LSTRP-published.xlsx'
LAYERS={'RADAR_Points':1,'RADAR_Polylines':1,'ACARS_Points':1,'Possible_MH370_Debris_Recovered':0,
        '7thArc_SingleLine':0,'Generalised_Flight_Path_Probabilities':0,
        'Search_And_Rescue_Search_Area2014':0,'WideSearchArea':0}
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def fetch(name,url):
    p=CACHE/name
    if not p.exists():
        r=requests.get(url,timeout=90)
        r.raise_for_status()
        if name.endswith('json'):assert 'error' not in r.json()
        p.write_bytes(r.content)
    return p
def entry(k,z=False):
    query='query?where=1%3D1&outFields=*&outSR=4326&'+('returnZ=true&f=json' if z else 'f=geojson')
    path=REST+k+'/FeatureServer/'+str(LAYERS[k])+'/'+query
    p=fetch('gaZ.json' if z else k+'.geojson',path)
    d=json.loads(p.read_text(encoding='utf8'))
    assert d['features'] and not d.get('exceededTransferLimit')
    return d['features'],p,path
def features(k,z=False):return entry(k,z)[0]
def placemarks():
    return {int(p['properties']['ItemID']):p['geometry']['coordinates'] for p in features('Possible_MH370_Debris_Recovered')}
def one(k,z=False):
    h=REST+k+'/FeatureServer'
    m=json.loads(fetch(k+'.json',h+'?f=json').read_text(encoding='utf8'))
    assert any(a['id']==LAYERS[k] for a in m['layers'])
    f,p,url=entry(k,z)
    return dict(layer=k,with_z=z,item=m['serviceItemId'],count=len(f),bytes=p.stat().st_size,
                sha256=digest(p),query=url,source=h+'/'+str(LAYERS[k]))
def main():
    with ThreadPoolExecutor(3) as pool:rows=list(pool.map(one,LAYERS))
    rows.append(one('RADAR_Polylines',True))
    df=pd.DataFrame(rows)
    idx=ROOT/'ga_sources.csv'
    if idx.is_file():
        old=pd.read_csv(idx)
        assert np.array_equal(old.sha256,df.sha256),'ArcGIS response changed. Compare geometry and metadata before rebuilding.'
    else:df.to_csv(idx,index=False)
    print(df[['layer','with_z','count','bytes']].to_string(index=False))
if __name__=='__main__':main()
