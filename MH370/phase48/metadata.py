"""EODMS catalogue schema, not the ordering API. NASA granules and public map metadata."""
from access import *
BASE='https://www.eodms-sgdot.nrcan-rncan.gc.ca/wes/rapi/'
COL='Radarsat2RawProducts'
GIBS='https://gibs.earthdata.nasa.gov/'
def canadian():
    yield 'rs2def',BASE+'collections/'+COL+'?format=json'
    yield 'rs2sample',BASE+'search?'+urlencode(dict(collection=COL,format='json',maxResults=1))
    for k in ['AVHRR19_G-NAVO-L2P-v1.0','AVHRR19_L-NAVO-L2P-v1.0','GPM_1CNOAA19MHS']:
        yield k,CMR+'granules.json?'+urlencode(dict(short_name=k,temporal='2014-03-07T19:05:00Z,2014-03-07T19:18:00Z',bounding_box='88,-3,99,10',page_size=30))
    yield 'cmr_therm',CMR+'collections.json?'+urlencode(dict(keyword='AVHRR-19',page_size=70))
    yield 'cmr_aqua',CMR+'collections.json?'+urlencode(dict(keyword='MODIS Aqua SST L2P',page_size=50))
    yield 'gibsday',GIBS+'wmts/epsg4326/best/1.0.0/MODIS_Aqua_Brightness_Temp_Band31_Night/default/2014-03-07/1km/6/14/48.png'
    yield 'gibsinfo',GIBS+'colormaps/v1.3/MODIS_Aqua_Brightness_Temp_Band31_Night.xml'
def layers():
    e=a.ET.fromstring(a.get('gibs'))
    for k in e.findall('.//{*}Layer'):
        name=k.findtext('{*}Identifier')
        if not name.startswith('MODIS_Aqua') or not ('Brightness_Temp_Band31_Night' in name or 'Cloud_Phase_Infrared_Night' in name):continue
        print(name,k.findtext('{*}Format'),k.findtext('{*}TileMatrixSetLink/{*}TileMatrixSet'),k.find('{*}ResourceURL').attrib.get('template',''))
        print([s for s in k.findall('{*}Dimension/{*}Value')[:2]])
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(canadian()),'metadata',sys.argv[2:])
    layers()
    for k in ['rs2def','rs2sample']:print(a.read(k)[:310])
