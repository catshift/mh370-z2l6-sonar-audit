"""Inventory only: contemporaneous public Global Fishing Watch data and documentation."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE;a.CACHE=HERE/'.cache';a.CACHE.mkdir(exist_ok=True)
def urls():
    yield 'fishing','https://zenodo.org/api/records/14982712'
    yield 'historical','https://raw.githubusercontent.com/GlobalFishingWatch/paper-global-footprint-of-fisheries/master/data_documentation/fishing_effort.md'
    yield 'data','https://globalfishingwatch.org/dataset-and-code-fishing-activity/'
    yield 'crossref','https://api.datacite.org/dois/10.5281/zenodo.14982712'
    yield 'zenodo','https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Global%20Fishing%20Watch%22&size=50'
    yield 'traffic','https://api.datacite.org/dois?query=%22vessel%20presence%22%20AND%20%22global%20fishing%20watch%22&page%5Bsize%5D=70'
if __name__=='__main__':a.harvest(dict(urls()),'catalog',sys.argv[1:])
