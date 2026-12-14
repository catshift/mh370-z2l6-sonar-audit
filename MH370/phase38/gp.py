"""Historical public indices, no authenticated queries. Restrict to EO imaging context."""
from orbits import *
from urllib.parse import quote
def inventory():
    for i,path in enumerate(['celestrak.com/NORAD/elements/resource.txt','www.celestrak.com/NORAD/elements/resource.txt',
               'celestrak.com/NORAD/elements/active.txt','celestrak.com/NORAD/elements/visual.txt',
               'www.planet4589.org/space/elements/','heavens-above.com/orbit.aspx?satid=38012']):
        yield 'way%d'%i,'https://web.archive.org/cdx/search/cdx?'+urlencode(dict(url=path,output='json',filter='statuscode:200',limit=150,**{'from':'201303','to':'201503'}))
    yield 'satdb_about','https://satdb.ethz.ch/about/'
    yield 'nasa','https://cmr.earthdata.nasa.gov/search/collections.json?keyword=pleiades&page_size=80'
    yield 'zenodo','https://zenodo.org/api/records?'+urlencode(dict(q='"two-line element" AND (historical OR dataset)',size=25))
    yield 'doi','https://api.datacite.org/dois?'+urlencode({'query':'"two-line element" AND (historical OR satellite)','page[size]':80})
    yield 'esa','https://eocat.esa.int/eo-catalogue/collections?limit=1000'
    yield 'esa_stac','https://stac.esa.int/collections'
    yield 'cnes','https://regards.cnes.fr/api/v1/rs-stac/collections'
    yield 'aer','https://api.oneatlas.airbus.com/api/v1/opensearch/description'
    yield 'nasa_time','https://eol.jsc.nasa.gov/Tools/OrbitalElements/'
    yield 'mc','https://www.mmccants.org/tles/'
    yield 'core','https://www.planet4589.org/space/elements/'
    yield 'orbit_history','https://www.planet4589.org/space/gcat/web/derived.html'
    yield 'search','https://stacindex.org/api/catalogs'
    yield 'archive','https://archive.org/advancedsearch.php?'+urlencode(dict(q='("two line elements" OR "celestrak") AND (2014 OR historical)',output='json',rows=60))
    yield 'csiro_iii','https://www.atsb.gov.au/sites/default/files/2024-02/mh370_csiro-ocean-drift-iiil.pdf'
if __name__=='__main__':a.harvest(dict(inventory()),'catalogues',sys.argv[1:])
