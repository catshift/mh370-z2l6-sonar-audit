"""Historical, March 2014 only. Compare Pléiades 1A to the previously checked Suomi NPP pass."""
from pathlib import Path
from urllib.parse import urlencode
import sys
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE
a.CACHE=HERE/'.cache';a.CACHE.mkdir(exist_ok=True)
def urls():
    for k,num in [('phr',38012),('suomi',37849),('phrB',39019)]:
        yield 'eth_'+k,'https://satdb.ethz.ch/api/satellitedata/?'+urlencode({'norad-id':num,'start-datetime':'20140301T0000','end-datetime':'20140401T0000','without-frequency-data':True})
    yield 'eth_info','https://satdb.ethz.ch/api-documentation/'
    yield 'eth_faq','https://satdb.ethz.ch/'
    yield 'npp_archive','https://viirs.umd.edu/SNOs/'
    yield 'space_history','https://planet4589.org/space/elems/'
    yield 'public_stats','https://celestrak.org/NORAD/archives/'
    yield 'public_history','https://www.space-track.org/documentation'
if __name__=='__main__':a.harvest(dict(urls()),'sources',sys.argv[1:])
