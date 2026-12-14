"""Test documented astronomy endpoints with two civilian AIS spacecraft and a control."""
from orb import *
import pandas as pd
def links():
    for norad in [37840,38047,37849,33063]:
        yield 'iau%d'%norad,'https://satchecker.cps.iau.org/tools/get-tle-data/?'+urlencode(dict(id=norad,id_type='catalog',start_date_jd=pd.Timestamp('2014-03-03').to_julian_date(),end_date_jd=pd.Timestamp('2014-03-12').to_julian_date()))
    yield 'radio','https://www.amsat.org/tle/historical/2014keps/ORBS.065'
    yield 'full','https://quaternion.live/'
    for i,k in enumerate(['weather','misc','science','engineering','last-30-days','tle-new']):
        yield 'cel'+str(i),'https://web.archive.org/cdx/search/cdx?'+urlencode(dict(url=f'celestrak.com/NORAD/elements/{k}.txt',output='json',filter='statuscode:200',limit=30,**{'from':'201402','to':'201404'}))
if __name__=='__main__':
    a.harvest(dict(links()),'other',sys.argv[1:])
    for k in dict(links()):
        if (a.CACHE/(k+'.body')).exists():print(k,a.read(k)[:110])
