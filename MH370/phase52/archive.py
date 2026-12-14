"""Look up former NCI pw31 Phase 1 survey directory and public replicas."""
from optimal import *
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
a.LOC=HERE;a.CACHE=CACHE
def inventory():
    q={'pw31':a.search(a.NCI,'pw31'),'record':'https://ecat.ga.gov.au/geonetwork/srv/api/records/0bf01609-fde2-3d9c-e054-00144fdd4fa6/formatters/xml',
       'raw':'https://researchdata.edu.au/mh370-phase-1-ga-4430/3439692',
       'gfp':'https://www.ausseabed.gov.au/data',
       'gmrt':'https://www.gmrt.org/services/GridServer?minlongitude=88.25&maxlongitude=88.55&minlatitude=-37.85&maxlatitude=-37.64&format=netcdf&resolution=max&layer=topo',
       'mgg':'https://www.ngdc.noaa.gov/ships/fugro_equator.html',
       'data':'https://data.gov.au/data/api/3/action/package_search?q=%22MH370%22%20AND%20%22Optimal%22&rows=2'}
    for h in ('dapds00','thredds'):
        for op in ('catalog','fileServer'):
            root=f'{h}.nci.org.au/thredds/{op}/pw31/'
            q[h+'_'+op]='https://web.archive.org/cdx/search/cdx?'+a.urlencode(dict(url=root,matchType='prefix',output='json',limit=500))
            if op=='catalog':q[h+'_live']='https://'+root+'bathymetry_processed/optimal_bathymetry/catalog.html'
    return q
def historic():
    return {f'tile{j:03d}':'https://web.archive.org/web/'+v[1]+'id_/'+v[2] for j,v in enumerate(a.js('dapds00_catalog')[1:]) if 'optimal_bathymetry/' in v[2] and v[3]=='text/html' and '?' not in v[2]}
if __name__=='__main__':
    if 'history' in sys.argv:a.harvest(historic(),'archives',sys.argv[2:])
    else:a.harvest(inventory(),'probe',sys.argv[1:])
