"""Natural Resources Canada public RADARSAT-2 raw catalogue. Searches only."""
from metadata import *
def query(start,end,n=500):
    d=a.js('rs2sample')['results'][0]
    field,=[r['id'] for r in d['metadata2'] if r['label']=='Date']
    return BASE+'search?'+urlencode(dict(collection=COL,query=f"({field}>='{start}Z' AND {field}<='{end}Z')",format='json',maxResults=n))
def probe():
    yield 'rs2event',query('2014-03-07T23:25:00','2014-03-08T00:36:00')
    yield 'rs2control',query('2014-03-07T00:00:00','2014-03-07T04:00:00')
    t=a.js('rs2sample')['results'][0]
    assert t['thisRecordUrl'].startswith(BASE+'record/'+COL+'/')
    yield 'rs2record',t['thisRecordUrl']+'?format=json'
    yield 'color',GIBS+'colormaps/v1.3/MODIS_Brightness_Temp_Band31.xml'
    yield 'gibstest',GIBS+'wmts/epsg4326/best/MODIS_Aqua_Brightness_Temp_Band31_Night/default/2014-03-07/1km/6/18/60.png'
    yield 'modis_sst',CMR+'granules.json?'+urlencode(dict(short_name='MODIS_A-JPL-L2P-v2019.0',temporal='2014-03-07T19:05:00Z,2014-03-07T19:18:00Z',bounding_box='88,-3,99,10',page_size=30))
def summary(k):
    v=a.js(k)
    print(k,{j:x for j,x in v.items() if j!='results'})
    p=v.get('results',[])
    print([x['title'] for x in p][:6])
    if p:
        print(p[0]['metadata2'][4],p[-1]['metadata2'][4])
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(probe()),'probe',sys.argv[2:])
    for k in ['rs2event','rs2control']:summary(k)
