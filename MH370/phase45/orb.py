"""Civilian AIS observability, using only published historic catalogues."""
from pathlib import Path
from urllib.parse import urlencode
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE;a.CACHE=HERE/'.cache';a.CACHE.mkdir(exist_ok=True)
def links():
    for i,k in enumerate(['orbcomm','other-comm','stations','active']):
        yield 'cat'+str(i),'https://web.archive.org/cdx/search/cdx?'+urlencode(dict(url=f'celestrak.com/NORAD/elements/{k}.txt',output='json',filter='statuscode:200',limit=200,**{'from':'201309','to':'201409'}))
    yield 'sat','https://space.skyrocket.de/doc_sdat/vesselsat-1.htm'
    yield 'gfw','https://globalfishingwatch.org/faqs/why-do-some-mmsis-downloadable-fishing-effort-data-add-up-to-more-than-24-hours/'
    yield 'orb2013','https://www.annualreports.com/HostedData/AnnualReportArchive/o/NASDAQ_ORBC_2013.pdf'
    yield 'orb2014','https://www.annualreports.com/HostedData/AnnualReportArchive/o/NASDAQ_ORBC_2014.pdf'
    yield 'gfw_change','https://globalfishingwatch.org/faqs/data-source-updates/'
    yield 'gfw_notes','https://globalfishingwatch.org/data/spire/'
def reports():
    for year in (2013,2014):
        import fitz
        b=a.get(f'orb{year}')
        if not b.startswith(b'%PDF'):continue
        with fitz.open(stream=b,filetype='pdf') as doc:
            for i,p in enumerate(doc):
                lines=' '.join(p.get_text().split())
                for key in ('LuxSpace','VesselSat','AIS-only','AIS microsat','AIS satellite','AIS payloads'):
                    j=lines.lower().find(key.lower())
                    if j>=0:print(year,i+1,lines[max(0,j-75):j+130]);break
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(links()),'sources',sys.argv[2:])
    for i in range(4):
        try:print(i,[v[1][:8] for v in a.js(f'cat{i}')[1:]][:30])
        except Exception:pass
    reports()
