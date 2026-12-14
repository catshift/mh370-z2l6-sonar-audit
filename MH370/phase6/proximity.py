"""Distances to historical approximations and satellite geometry. No surface track proves coverage."""
from study import *
import hashlib,os
import shapely as sh
from scipy.spatial import cKDTree
from functools import lru_cache
sys.path.insert(0,str(HOME.parent))
root=Path.cwd()
import analysis as base
os.chdir(root)
SHA='0b4a2a8075d594caf9e51fe1807e2ac15540358c'
AIS={'oi-2018-ship':'9f7673ff191776e068b3ea25973158336a043a3b06f384dd031f0726a9166d99',
     'oi-2025-ship':'2e1dc75492622bf77a45713346632967e85570e820549f6751523949d56bc633'}
def AISfile(name):
    src=HOME.parent/'research'/(name+'.geojson')
    if not src.is_file():
        import requests
        src=CACHE/(name+'.geojson')
        if not src.is_file():
            u=f'https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/{SHA}/layers/{name}.geojson'
            r=requests.get(u,timeout=75);r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==AIS[name]
            src.write_bytes(r.content)
    b=src.read_bytes()
    assert hashlib.sha256(b).hexdigest()==AIS[name]
    return json.loads(b)['features']
@lru_cache(None)
def shapes(which):
    if which=='OI18':
        u=json.loads((HOME.parent/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
        return base.unary_union([base.geo(f) for f in u['features'] if f['properties']['kind']=='covered'])
    if which=='ship25':
        return base.unary_union([base.geo(f) for f in AISfile('oi-2025-ship') if f['properties']['kind']=='ship-footprint'])
    if which=='ship18':return sh.multipoints([base.geo(f) for f in AISfile('oi-2018-ship') if f['properties']['kind']=='ship-event'])
    if which=='ATSB':
        return base.geo(json.loads((HOME.parent/'atsb-2014-2017-all-coverage.geojson').read_text(encoding='utf8'))['features'][0])
    raise ValueError(which)
@lru_cache(None)
def arcline(ft=40000):
    lat=np.arange(-41.5,-29.0,.01)
    lon=np.array([base.brentq(lambda x:base.error(x,y,ft),70,110) for y in lat])
    return sh.LineString(np.column_stack(base.xy(lon,lat)))
def signed(points,geom):
    return sh.distance(points,geom.boundary)*np.where(sh.contains(geom,points),-1.,1.)
def enrich(df,ships=True):
    x,y=df.x.to_numpy(),df.y.to_numpy()
    pts=sh.points(*base.xy(x,y))
    for ft in (0,20000,40000):df[f'arc_{ft}_nm']=sh.distance(pts,arcline(ft))/1.852
    df['OI18_km']=signed(pts,shapes('OI18'))
    if ships:
        df['ship25_area_km']=signed(pts,shapes('ship25'))
        df['ship18_event_km']=sh.distance(pts,shapes('ship18'))
    return df
def profile():
    import geolocate as gl
    u=gl.lines().query('offset_m==0').copy().reset_index(drop=True)
    q=enrich(u)
    q.to_csv(HOME/'review_arc.csv',index=False,float_format='%.6f')
    print(q.groupby('segment')[q.columns[-6:].to_list()].agg(['min','median','max']).round(3).to_string())
    s=enrich(gl.markers())
    s.to_csv(HOME/'review_distances.csv',index=False,float_format='%.6f')
    print(s.query('kind=="pink"')[['id',*q.columns[-6:]]].round(2).to_string(index=False))
if __name__=='__main__':profile()
