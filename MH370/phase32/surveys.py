"""Follow public record links, feature catalogues, service descriptors and publicly archived pages."""
from archives import *
def templates():
    yield 'nci_full',NCI+'csw?'+urlencode(dict(service='CSW',version='2.0.2',request='GetRecordById',outputSchema='http://www.isotc211.org/2005/gmd',elementSetName='full',id='f3092_9987_3313_4540'))
    yield 'nci_html',NCI+'catalog.search#/metadata/f3092_9987_3313_4540'
    yield 'nci_xml',NCI+'api/records/f3092_9987_3313_4540/formatters/xml'
    yield 'ga_wild',search(GA).replace('%25MH370%25','%2AMH370%2A')
    yield 'ga_files','https://ecat.ga.gov.au/geonetwork/srv/api/records/150685'
    yield 'zen25','https://zenodo.org/api/records?'+urlencode(dict(q='MH370 AND (sonar OR bathymetry OR Fugro)',size=25))
    yield 'arcover',arc_items('orgid:wfNKYeHsOyaFyPw3 AND (MH370 OR Fugro OR Ausseabed OR "deep tow" OR "Dong Hai")')
    yield 'arcsonar',arc_items('("synthetic aperture sonar" OR "Fugro Equator" OR "Fugro Discovery" OR "AUV" OR "side scan sonar") AND (Southern Indian Ocean OR MH370)')
    for r in js('arc')['results']:
        if r['type']=='Feature Service' and 'contact' in r['title'].lower():
            yield r['title'].replace(' ','_'),r['url']+'?f=json'
    for m in sorted(set(re.findall('[0-9a-f]{32}',read('story')))):
        if m in (M,'fb03429fe43c4b799aef4c876974561c','22f123825d52478cb3b262e23a49a600'): continue
        yield 'id_'+m,ARC+'content/items/'+m+'?f=json'
    for i,d in enumerate(['dapds00.nci.org.au/thredds/catalog/iy57/','thredds.nci.org.au/thredds/catalog/iy57/',
                        'geonetwork.nci.org.au/geonetwork/srv/eng/catalog.search#/metadata/f3092_9987_3313_4540',
                        'dapds00.nci.org.au/thredds/fileServer/iy57/']):
        yield f'way{i}','https://web.archive.org/cdx/search/cdx?'+urlencode(dict(url=d+'*',output='json',filter='statuscode:200',limit=500))
def sub():
    for kind in ['MH370_Phase_2_contacts','Contact_Locations']:
        a=js(kind)
        address=dict(templates())[kind].split('?')[0]
        for f in a.get('layers',[]):
            k=f['id'];u=address+f'/{k}'
            yield f'{kind}_{k}_info',u+'?f=json'
            yield f'{kind}_{k}_points',u+'/query?where=1%3D1&outFields=*&outSR=4326&f=geojson'
    for g in sorted(CACHE.glob('id_*.body')):
        f=json.loads(g.read_bytes())
        if f.get('type')=='Web Map':yield 'web_'+f['id'],ARC+'content/items/'+f['id']+'/data?f=json'
if __name__=='__main__':
    if 'layers' in sys.argv:harvest(dict(sub()),'layers')
    else:harvest(dict(templates()),'links',sys.argv[1:])
