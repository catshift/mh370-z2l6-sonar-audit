"""Archive the public case-study text and identify actually provided artefacts."""
from pathlib import Path
from urllib.parse import urljoin
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE;a.CACHE=HERE/'.cache';a.CACHE.mkdir(exist_ok=True)
URL='https://millardr.github.io/abyssal/mh370-case-study.html'
def inventory():
    return dict(case=URL,project=urljoin(URL,'./'),repo='https://api.github.com/repos/millardr/abyssal',
           case_archive='https://web.archive.org/cdx/search/cdx?url=millardr.github.io/abyssal/mh370-case-study.html&filter=statuscode:200&output=json')
def read(k):
    from bs4 import BeautifulSoup
    return BeautifulSoup(a.get(k),'html.parser')
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    if 'fetch' in sys.argv:a.harvest(inventory(),'catalog',sys.argv[2:])
    for k in ['case','project']:
        b=read(k)
        print(k,b.title)
        print([t.get('href') for t in b.select('a[href]') if any(i in t['href'] for i in ('github','zenodo','mh370','.zip','/data'))][:12])
        if k=='case':
            links=[(v.get('src'),v.get('alt')) for v in b.find_all('img')]
            print(len(links),links[-5:])
            print(b.get_text(' ',strip=True)[-760:])
