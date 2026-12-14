"""Public published layer catalogue. Esri's GFW layers include all vessels, unlike fishing-only downloads."""
from pathlib import Path
from urllib.parse import urlencode
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE;a.CACHE=HERE/'.cache';a.CACHE.mkdir(exist_ok=True)
HOST='https://globalfishingw.maps.arcgis.com/sharing/rest/'
PUBLIC='https://www.arcgis.com/sharing/rest/'
def discover():
    yield 'site','https://globalfishingwatch.org/platform-update/explore-global-fishing-watch-data-via-esris-arcgis-online/'
    yield 'portal',HOST+'portals/self?f=json'
    for i,q in enumerate(['"Global Fishing Watch" "Vessel presence"','"AIS Vessel Presence"','"Global Fishing Watch" "Daily"','owner:GlobalFishingWatch']):
        yield f'q{i}',PUBLIC+'search?'+urlencode(dict(q=q,f='json',num=100))
def layers():
    info=a.js('portal')
    for i,k in enumerate(['search','community/groups']):
        yield 'org'+str(i),PUBLIC+k+'?'+urlencode(dict(q='orgid:'+info['id'],num=100,f='json'))
def docs():
    for x in a.js('org0')['results']:
        if x.get('access')=='public' and 'presence' in x['title'].lower():
            for suffix,label in [('','item'),('/data','config')]:
                yield label+x['id'],PUBLIC+'content/items/'+x['id']+suffix+'?f=json'
if __name__=='__main__':
    task=sys.argv[1]
    a.harvest(dict(dict(discover=discover,layers=layers,docs=docs)[task]()),task,sys.argv[2:])
