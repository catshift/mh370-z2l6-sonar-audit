"""Independent minimum geodesic distance to actual published ship positions, all speeds."""
from pathlib import Path
import sys
HERE50=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE50.parent/'phase34'))
from tracks import *
from pyproj import Geod
G=Geod(ellps='WGS84')
def later():
    v=pd.read_csv(HERE50/'local.csv').query('r == 1000')[['tag','x','y']].reset_index(drop=True)
    for prefix,legs in [('y18',[-1,-2,-3,-4]),('y25',[1,2,3]),('dec',[5])]:
        a=pd.concat([raw(j) for j in legs],ignore_index=True)
        for sub,filt in [('',np.ones(len(a),bool)),('_slow',(a.kts<=6.5)|a.kts.isna())]:
            t=a[filt].reset_index(drop=True)
            ds=G.inv(*[v.copy() for v in np.broadcast_arrays(v.x.to_numpy()[:,None],v.y.to_numpy()[:,None],t.lon.to_numpy(),t.lat.to_numpy())])[2]/1000
            v[prefix+sub]=ds.min(1)
            v[prefix+sub+'_utc']=t.utc.to_numpy()[ds.argmin(1)]
    obj=json.loads((HERE50.parent/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    from pyproj import CRS,Transformer
    tf=Transformer.from_crs(4326,CRS.from_proj4('+proj=aeqd +lat_0=-38 +lon_0=88.3 +datum=WGS84 +units=m'),always_xy=True)
    def project(g):return sh.transform(g,tf.transform,interleaved=False)
    u=sh.union_all([sh.make_valid(project(sh.geometry.shape(f['geometry']))) for f in obj['features'] if f['properties']['kind']=='covered'])
    v['traced']=sh.distance(project(sh.points(v.x.to_numpy(),v.y.to_numpy())),u)/1000
    print(v[v.tag.str.startswith(('D','T'))][['tag','y18','y25','dec','traced']].round(2).to_string(index=False))
    v.to_csv(HERE50/'later.csv',index=False,float_format='%.8f')
if __name__=='__main__':later()
