from catalog import *
def alt():
    base='https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/'
    yield 'readme',base+'README.txt'
    for k in ['ncei','latest']:
        yield k,base+'?list-type=2&delimiter=/&prefix='+k+'/'
    for k,tag in [('v2011','gdp-v2.01.1'),('v201','gdp-v2.01'),('v200','gdp_v2.00')]:
        yield k,base+'latest/'+tag+'.zarr/.zmetadata'
    for tag in ['jul24','dec24','may25']:
        src=base+'experimental/gdp6h_ragged_'+tag+'.zarr/'
        yield tag,src+'.zmetadata'
        for v in ['location_type','id']:
            yield tag+v,src+v+'/0'
    yield 'ain','https://erddap.aoml.noaa.gov/hdb/erddap/info/index.json?page=1&itemsPerPage=500'
if __name__=='__main__':a.harvest(dict(alt()),'alternatives',sys.argv[1:])
