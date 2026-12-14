"""Public bulk-year archival elements, local analysis of March 2014 civilian satellite geometry."""
from orb import *
BASE='https://huggingface.co/'
RESOURCE='juliensimon/space-track-tle-history'
def lists():
    yield 'tlelist',BASE+'api/datasets/'+RESOURCE+'/tree/main/data?expand=true'
    yield 'tledoc',BASE+'datasets/'+RESOURCE+'/raw/main/README.md'
    yield 'hf',BASE+'api/datasets/'+RESOURCE
    yield 'qt','https://quaternion.live/'
    yield 'amsat','https://www.amsat.org/tle/historical/2014keps/'
    yield 'satcat','https://celestrak.org/pub/satcat.csv'
if __name__=='__main__':
    if 'info' in sys.argv:a.harvest(dict(lists()),'public',[i for i in sys.argv if i in dict(lists())])
    if a.js('hf').get('gated'): print('login required, metadata only')
