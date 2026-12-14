"""Official illustrated examples. Retain separately from catalogue evidence."""
from archives import *
def images():
    for f in js('Contact_Locations_0_points')['features']:
        p=f['properties']
        for j in range(1,4):
            url=(p['Image_'+str(j)] or '').strip()
            if url and url.startswith('https://mh370-storymap.ausseabed.gov.au/'):
                yield 'image_%02d_%d'%(p['FID'],j),url
def extra():
    for h in ('dapds00','thredds'):
        for i,t in enumerate(['File_Links.txt','READ_ME.txt','gis/catalog.html','gis/data_holidays/catalog.html','gis/tracklines/catalog.html',
            'documents/contact_reports/Contact Investigation Report GP-012.pdf','documents/contact_reports/Contact Report FE0005_Rev2_ROV.pdf']):
            service='catalog/' if 'catalog' in t else 'fileServer/'
            yield f'public_{h}_{i}',f'https://{h}.nci.org.au/thredds/{service}iy57/{t}'
    for idx,pattern in enumerate(['*nci.org.au/thredds/fileServer/iy57/','dapds00.nci.org.au/thredds/catalog/iy57/gis/','dapds00.nci.org.au/thredds/fileServer/iy57/','thredds.nci.org.au/thredds/fileServer/iy57/']):
        if idx==0:continue
        yield 'archived_'+str(idx),'https://web.archive.org/cdx/search/cdx?'+urlencode(dict(url=pattern+'*',output='json',limit=100))
    for i,p in enumerate(['File_Links.txt','gis/data_holidays/catalog.html','documents/contact_reports/Contact Investigation Report GP-012.pdf']):
        service='catalog/' if 'catalog' in p else 'fileServer/'
        yield f'wayback_{i}','https://archive.org/wayback/available?'+urlencode(dict(url=f'https://dapds00.nci.org.au/thredds/{service}iy57/{p}'))
if __name__=='__main__':
    harvest(dict([*images(),*extra()]),'examples',sys.argv[1:])
