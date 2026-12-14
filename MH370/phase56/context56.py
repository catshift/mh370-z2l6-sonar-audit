"""Carry the earlier ship series, footprints and known first-stage void catalogue to the check sites."""
from pathlib import Path
import sys
P56=Path(__file__).resolve().parent
sys.path.insert(0,str(P56.parent/'phase34'))
from tracks import *
from pyproj import Geod,Transformer
from shapely.geometry import shape
G=Geod(ellps='WGS84')
def pair(a,b):
    return G.inv(*[q.copy() for q in np.broadcast_arrays(a.x.to_numpy()[:,None],a.y.to_numpy()[:,None],b.x.to_numpy(),b.y.to_numpy())])[2]/1000
def context():
    d=pd.read_csv(P56/'validation.csv')
    v=d[['tag','x','y']].copy()
    for name,legs in [('s18',[-1,-2,-3,-4]),('s25',[1,2,3]),('sdec',[5])]:
        boat=pd.concat([raw(i) for i in legs],ignore_index=True).rename(columns={'lon':'x','lat':'y'})
        dist=pair(v,boat)
        v[name]=dist.min(axis=1)
        v[name+'_slow']=dist[:,(boat.kts.isna()|(boat.kts<=6.5)).to_numpy()].min(1)
        v[name+'_utc']=boat.utc.to_numpy()[dist.argmin(1)]
    obj=json.loads((P56.parent/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    tf=Transformer.from_crs(4326,'+proj=aeqd +lat_0=-36 +lon_0=91.5 +datum=WGS84 +units=m',always_xy=True)
    project=lambda geo:sh.transform(geo,tf.transform,interleaved=False)
    b=sh.union_all([sh.make_valid(project(shape(f['geometry']))) for f in obj['features'] if f['properties']['kind']=='covered'])
    pts=project(sh.points(v.x.to_numpy(),v.y.to_numpy()))
    v['trace18']=sh.distance(pts,b.boundary)*np.where(sh.contains(b,pts),-1,1)/1000
    for nam,file,field in [('hole','phase6/void_ranking.csv','id'),('target','phase32/crosswalk.csv','ref')]:
        a=pd.read_csv(P56.parent/file).rename(columns={'lon':'x','lat':'y'})
        dist=pair(v,a)
        v[nam]=a[field].to_numpy()[np.nanargmin(dist,1)]
        v[nam+'_km']=np.nanmin(dist,1)
    v.to_csv(P56/'context.csv',index=False,float_format='%.8f')
    print(v[v.tag.isin(('Q01','Q05','T2','X01','X02','X04','X07','X08','X09'))][['tag','s18','s25','sdec','trace18','hole','hole_km','target','target_km']].round(2).to_string(index=False))
if __name__=='__main__':context()
