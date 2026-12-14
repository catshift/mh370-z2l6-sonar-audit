"""Locate thermal measurements for the DNB exposure. Anonymous metadata only."""
from pathlib import Path
from urllib.parse import urlencode
import sys
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase32'))
import archives as a
a.LOC=P;a.CACHE=P/'.cache';a.CACHE.mkdir(exist_ok=True)
CMR='https://cmr.earthdata.nasa.gov/search/granules.json?'
def sites():
    for prod in ['SVM12','SVM13','SVI04','SVM15']:
        yield prod,'https://globalnightlight.s3.amazonaws.com/?prefix=201403/'+prod+'_npp_d20140307_t18'
    yield 'jpss','https://noaa-jpss.s3.amazonaws.com/?delimiter=/&prefix=SNPP/VIIRS/'
    for prod in ['VNP02MOD','VNP03MOD','VNP02IMG','VNP46A1','VIIRS_NPP-STAR-L2P-v2.80','VIIRS_NPP-NAVO-L2P-v3.0']:
        time='2014-03-07T18:55:00Z,2014-03-07T18:56:00Z'
        if prod=='VNP46A1': time='2014-03-07T00:00:00Z,2014-03-08T23:59:59Z'
        yield prod,CMR+urlencode(dict(short_name=prod,temporal=time,point='94.12915,5.36855',page_size=40))
    yield 'navo','https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.nodc%3AGHRSST-VIIRS_NPP-NAVO-L2P'
    yield 'access','https://www.ncei.noaa.gov/data/oceans/ghrsst/L2P/VIIRS_NPP/NAVO/2014/066/'
def main():
    a.harvest(dict(sites()),'lookup',sys.argv[1:])
    out=[]
    for k,v in sites():
        if not v.startswith(CMR):continue
        if not (a.CACHE/(k+'.body')).exists():continue
        for r in a.js(k)['feed']['entry']:
            for l in r['links']:
                if not l.get('inherited') and l['rel'].endswith('/data#'):
                    out.append(dict(id=k,start=r['time_start'],end=r['time_end'],file=r['title'],url=l['href']))
    a.pd.DataFrame(out).to_csv(P/'granules.csv',index=False)
if __name__=='__main__':main()
