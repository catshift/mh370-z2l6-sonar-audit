"""Read archived catalogues of NCI iy57 from dated CDX records; these are not sonar samples."""
from archives import *
def sources():
    for i,row in enumerate(js('way0')[1:]):
        if row[3]!='text/html':continue
        if 'Creative_Commons' in row[2]:continue
        if 'iy57' not in row[2] or not row[2].startswith('https://dapds00.nci.org.au/thredds/catalog/iy57/'):continue
        yield f'history_{i:02d}','https://web.archive.org/web/'+row[1]+'id_/'+row[2]
    for key in ['fileServer','dodsC']:
        for host in ['thredds.nci.org.au','dapds00.nci.org.au']:
            yield f'cdx_{host.split(".")[0]}_{key}','https://web.archive.org/cdx/search/cdx?'+urlencode(dict(url=f'{host}/thredds/{key}/iy57/',matchType='prefix',output='json',limit=250))
    for k in ['25164899','25164909']:
        yield 'peer_'+k,'https://zenodo.org/api/records/'+k
if __name__=='__main__':harvest(dict(sources()),'history',sys.argv[1:])
