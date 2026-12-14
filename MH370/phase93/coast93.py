"""Independent mainland intercept checks. Illustrative mixed speeds are not predicted arrivals."""
from geometry93 import *
import shapely as sh
from scipy.ndimage import map_coordinates
sys.path[:0]=[str(R/p) for p in ('phase5','phase16')]
import coasts,windows
def check(a):
    poly=sh.Polygon(next(u for i,u in coasts.read() if i==6))
    if not poly.is_valid:poly=sh.make_valid(poly)
    sh.prepare(poly)
    lon,lat,topo=windows.topo('floor22.nc')
    x,y=a.x.to_numpy(),a.y.to_numpy()
    head,_,metres=G.inv(x,y,np.full(len(x),X[3]),np.full(len(x),Y[3]))
    steps=1600
    def rep(z):return np.repeat(z,steps)
    ranges=np.arange(steps)*250.+125.
    assert metres.min()>ranges.max()
    p,q,_=G.fwd(rep(x),rep(y),rep(head),rep(metres)-np.tile(ranges,len(x)))
    assert p.min()>lon.min() and p.max()<lon.max() and q.min()>lat.min() and q.max()<lat.max()
    z=map_coordinates(topo,[(q-lat[0])*60,(p-lon[0])*60],order=1).reshape(-1,steps)
    land=sh.contains_xy(poly,p,q).reshape(-1,steps)
    assert not land[:,-1].any()
    v=a[['group','x','y','case']].copy()
    v['land']=land.sum(axis=1)*.25
    v['first_ocean']=np.argmax(~land,axis=1)*.25
    v['topo']=(z>0).sum(axis=1)*.25
    v['to200']=np.argmax(z< -200.,axis=1)*.25
    v['to1000']=np.argmax(z< -1000.,axis=1)*.25
    v['peak_m']=z.max(axis=1)
    for c in [3,5,7]:
        v['earlier_'+str(c)]=v['first_ocean']*(1/(1.494-.00025*(abs(y)+abs(Y[3])))-1/c)
    return v
if __name__=='__main__':
    a=pd.read_csv(P/'actual.csv.gz')
    u=pd.concat([a[a.group=='timing'].iloc[::5],a[a.group=='GA'].iloc[::5],a[a.group=='end']])
    z=check(u)
    print(z.groupby('group')[['land','first_ocean','topo','to200','to1000','earlier_5']].agg(['min','max']).round(2).to_string())
    print(z.tail(1).round(3).to_string(index=False))
    z.to_csv(P/'coast.csv',index=False,float_format='%.10g')
