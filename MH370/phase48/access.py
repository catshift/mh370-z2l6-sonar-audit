"""Open catalogue discovery. No orders, communications, registration or authenticated endpoints."""
from pathlib import Path
from urllib.parse import urlencode
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE;a.CACHE=HERE/'.cache';a.CACHE.mkdir(exist_ok=True)
CMR='https://cmr.earthdata.nasa.gov/search/'
def discover():
    yield 'mda','https://gsiportal.mda.space/Guide'
    yield 'mda_home','https://gsiportal.mda.space/'
    yield 'canada','https://www.eodms-sgdot.nrcan-rncan.gc.ca/wes/rapi/collections'
    yield 'canada2','https://data.eodms-sgdot.nrcan-rncan.gc.ca/'
    yield 'esa','https://eocat.esa.int/eo-catalogue/collections/TerraSAR-X_TanDEM-X.full.archive.and.tasking?httpAccept=text%2Fhtml'
    yield 'dlr','https://geoservice.dlr.de/eoc/ogc/stac/v1/collections'
    yield 'dlr2','https://eoweb.dlr.de/egp/'
    yield 'isro','https://bhoonidhi.nrsc.gov.in/bhoonidhi-api/index.html'
    yield 'korea','https://www.si-imaging.com/'
    yield 'stac','https://stac.maap-project.org/collections'
    yield 'gibs','https://gibs.earthdata.nasa.gov/wmts/epsg4326/best/1.0.0/WMTSCapabilities.xml'
    for k in ['MYD021KM','MYD03','MYD35_L2','MYD06_L2','MYD02QKM','MYD28L2','AVHRR19_G','AVHRR19_L','AQUA_MODIS_L2_SST','AQUA_MODIS_L2_SST4']:
        pars=dict(short_name=k,temporal='2014-03-07T19:05:00Z,2014-03-07T19:18:00Z',bounding_box='88,-3,99,10',page_size=30)
        yield k,CMR+'granules.json?'+urlencode(pars)
    for k,n in [('rs2','RADARSAT-2'),('noaa19','NOAA-19'),('tsx','TerraSAR-X')]:
        yield k,CMR+'collections.json?'+urlencode(dict(platform=n,page_size=100))
if __name__=='__main__':a.harvest(dict(discover()),'access',sys.argv[1:])
