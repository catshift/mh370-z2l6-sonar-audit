"""Catalogue-level public metadata queries. No authentication or write requests."""
import sys,requests,json,re
from hashlib import sha256
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode
import pandas as pd
from xml.etree import ElementTree as ET
LOC=Path(__file__).resolve().parent
CACHE=LOC/'.cache'
CACHE.mkdir(exist_ok=True)
GEO='https://warehouse.ausseabed.gov.au/geoserver/'
ARC='https://www.arcgis.com/sharing/rest/'
NCI='https://geonetwork.nci.org.au/geonetwork/srv/eng/'
GA='https://ecat.ga.gov.au/geonetwork/srv/eng/'
M='038a72439bfa4d28b3dde81cc6ff3214'
def search(base,query='MH370'):
    return base+'csw?'+urlencode(dict(service='CSW',version='2.0.2',request='GetRecords',resultType='results',outputFormat='application/xml',typeNames='csw:Record',elementSetName='full',maxRecords=100,constraintlanguage='CQL_TEXT',constraint_language_version='1.1.0',constraint=f"AnyText LIKE '%{query}%'"))
def arc_items(key):
    return ARC+'search?'+urlencode(dict(q=key,f='json',num=100))
def initial():
    return {
        'ncisearch':search(NCI),'ncicode':search(NCI,'iy57'),'gasearch':search(GA),
        'ncirecords':NCI+'api/records?any=MH370',
        'thredds':'https://thredds.nci.org.au/thredds/catalog.xml',
        'dap':'https://dapds00.nci.org.au/thredds/catalog.xml',
        'published':'https://pid.geoscience.gov.au/dataset/ga/120962',
        'ecat':'https://ecat.ga.gov.au/geonetwork/srv/api/records/120962/formatters/xml',
        'ga':'https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release',
        'nci':'https://www.nci.org.au/services/data-collections-and-services',
        'wms':GEO+'wms?service=WMS&request=GetCapabilities&version=1.3.0',
        'wcs':GEO+'wcs?service=WCS&request=GetCapabilities&version=2.0.1',
        'wfs':GEO+'wfs?service=WFS&request=GetCapabilities&version=2.0.0',
        'story':ARC+'content/items/'+M+'/data?f=json',
        'arc':arc_items('MH370 AND (sonar OR Fugro OR ATSB OR bathymetry OR wreck)'),
        'dataau':'https://data.gov.au/data/api/3/action/package_search?q=MH370&rows=500',
        'datacite':'https://api.datacite.org/dois?query=MH370%20AND%20(sonar%20OR%20bathymetry)&page%5Bsize%5D=100',
        'archive':'https://archive.org/advancedsearch.php?'+urlencode(dict(q='(MH370 AND (sonar OR Fugro OR bathymetry)) OR (identifier:iy57*)',output='json',rows=100)),
        'zenodo':'https://zenodo.org/api/records?'+urlencode(dict(q='MH370 AND (sonar OR bathymetry OR Fugro)',size=60)),
        'pangaea':'https://www.pangaea.de/advanced/search.php?q=MH370&count=100'
    }
def retrieve(item,force=False):
    key,url=item
    tmp=CACHE/(key+'.json')
    file=CACHE/(key+'.body')
    if tmp.exists() and not force:return json.loads(tmp.read_text(encoding='utf8'))
    rec=dict(id=key,url=url)
    try:
        with requests.get(url,stream=True,timeout=(15,50),headers={'Accept':'*/*'}) as r:
            data=bytearray()
            for chunk in r.iter_content(262144):
                data.extend(chunk)
                if len(data)>48_000_000:raise ValueError('metadata size guard')
            rec.update(status=r.status_code,length=len(data),type=r.headers.get('Content-Type'),last=r.headers.get('Last-Modified'),
                  sha256=sha256(data).hexdigest(),resolved=r.url)
            file.write_bytes(data)
    except Exception as exc:rec['error']=repr(exc)[:160]
    tmp.write_text(json.dumps(rec,ensure_ascii=False),encoding='utf8')
    print(key,rec.get('status'),rec.get('length'),rec.get('error',''),flush=True)
    return rec
def harvest(queries,name,force=()):
    with ThreadPoolExecutor(4) as pool:
        results=list(pool.map(lambda r:retrieve(r,r[0] in force),queries.items()))
    pd.DataFrame(results).to_csv(LOC/f'{name}.csv',index=False)
def get(k):return (CACHE/(k+'.body')).read_bytes()
def read(k):return get(k).decode('utf8','replace')
def js(k):return json.loads(get(k))
if __name__=='__main__':harvest(initial(),'catalogs',sys.argv[1:])
