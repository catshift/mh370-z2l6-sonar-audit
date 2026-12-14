"""Inspect the public ArcGIS ImageServer endpoint and its time axis."""
from arc import *
ID='7d8249a1f54b4524ab6b716b5cceb427'
def url():
    x=a.js('item'+ID)
    assert x['access']=='public' and x['owner']=='Global_Fishing_Watch'
    u=x['url'];assert u.startswith('https://tiledimageservices7.arcgis.com/') and u.endswith('/ImageServer')
    return u
def endpoints():
    for k,u in [('service',''),('multi','/multiDimensionalInfo'),('slices','/slices'),('key','/keyProperties')]:
        yield k,url()+u+'?f=json'
if __name__=='__main__':a.harvest(dict(endpoints()),'service',sys.argv[1:])
