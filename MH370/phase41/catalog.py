"""Metadata corroboration, not a substitution for the version-pinned drifter tracks."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE;a.CACHE=HERE/'.cache';a.CACHE.mkdir(exist_ok=True)
def candidates():
    site='https://www.aoml.noaa.gov/'
    yield 'meta',site+'phod/gdp/interpolated/meta/all.php'
    yield 'directory',site+'ftp/pub/phod/buoydata/'
    yield 'hourly',site+'phod/gdp/hourly_data.php'
    aws='https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/'
    yield 'aws',aws+'?list-type=2&delimiter=/'
    yield 'experimental',aws+'?list-type=2&delimiter=/&prefix=experimental/'
    yield 'erddap','https://erddap.aoml.noaa.gov/hdb/erddap/info/drifter_6h/index.json'
    yield 'hourinfo','https://erddap.aoml.noaa.gov/hdb/erddap/info/drifter_hourly/index.json'
    yield 'dirall',site+'ftp/pub/phod/buoydata/dirall.dat'
if __name__=='__main__':a.harvest(dict(candidates()),'catalog',sys.argv[1:])
