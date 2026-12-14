"""Historical coverage, figure evidence and later surface-vessel proxies at centers and section geometry."""
from axis82 import *
sys.path[:0]=[str(ROOT/p) for p in ['phase71','phase34']]
import update as up
tr=up.tr
import shapely as sh
REF82='8d6efa424a9ef42743f67dcc7ca0163efca7678c'
def newest(ref):
    root,meta=up.snapshot(ref)
    load=tr.m.load
    tr.m.load=lambda j:root if j==7 else load(j)
    w=tr.raw(7)
    earlier=up.snapshot(up.REF)[0]
    tr.m.load=lambda j:root if j==7 else earlier if j==6 else load(j)
    base=tr.raw(6)
    meta.update(n=len(w),utc=str(w.utc.iloc[-1]),added=len(w)-len(base),prefix=w.iloc[:len(base)].equals(base))
    print(meta,flush=True)
    pd.DataFrame([meta]).to_csv(P82/('snapshot_'+ref[:9]+'.csv'),index=False)
def queries():
    centres=pd.read_csv(P82/'check.csv')[['id','x','y']].copy()
    summary=pd.read_csv(P82/'panels.csv').query('limit==.03').copy()
    summary['id']=['segment'+str(i) for i in summary.block]
    earlier=pd.read_csv(ROOT/'phase6'/'void_audit.csv')
    points=pd.read_csv(ROOT/'phase79'/'sites.csv').query("kind=='mark' or id=='M04'")
    d=pd.concat([t[['id','x','y']] for t in [centres,summary,earlier,points]],ignore_index=True)
    t=pd.read_csv(ROOT/'phase74'/'ten.csv')
    for v in t.itertuples():d.loc[len(d)]=[f'T{v.rank:02d}',v.lon,v.lat]
    return d
def compare(d,legs=[1,2,3,7]):
    a=d.copy()
    p=a.x.to_numpy();q=a.y.to_numpy()
    pts=sh.points(*tr.m.metre(p,q))
    def distance(group,mode):
        geom=sh.union_all(np.concatenate([tr.segments(j,mode)[0] for j in group]))
        return sh.distance(pts,geom)/1000.
    for mode in ('circles','published','adjacent','all_speeds','slow4'):
        a['sc_'+mode]=distance([-1,-2,-3,-4],mode)
        a['armada_'+mode]=distance(legs,mode)
    a['early_armada']=distance([1,2,3,6],'published')
    a['added_diff']=a.armada_published-a.early_armada
    for tag,group in [('sc',[-1,-2,-3,-4]),('recent',legs),('dec',[7])]:
        ship=pd.concat([tr.raw(j) for j in group],ignore_index=True)
        coords=np.column_stack(tr.m.metre(ship.lon.to_numpy(),ship.lat.to_numpy()))
        ds,i=cKDTree(coords).query(sh.get_coordinates(pts))
        a[tag+'_km']=ds/1000
        a[tag+'_time']=ship.utc.to_numpy()[i]
        a[tag+'_kts']=ship.kts.to_numpy()[i]
    xy=tr.cart(p,q)
    v=tr.p.to_pixels(xy,18)
    z,clip=tr.ground(18)
    valid=tr.map_coordinates(clip,v[:,::-1].T,order=0,cval=0)&(q< -33.)
    a['on_map']=valid
    ds=[]
    for col,b,m in tr.p.mass(18):
        d0=cKDTree(z[m&clip]).query(xy)[0]-cKDTree(z[~m&clip]).query(xy)[0]
        ds.append(np.where(valid,d0,np.nan))
        if col==60 and b==1:a['u18']=ds[-1]
    a['u18_min']=np.min(ds,axis=0)
    a['u18_max']=np.max(ds,axis=0)
    a['frame']=cKDTree(z[~clip]).query(xy)[0]
    for name,m in tr.m.lines():
        if name.startswith('Ocean Infinity 2018'):
            b=sh.Polygon(tr.cart(*m.T))
            a['caption']=sh.distance(b.boundary,sh.points(xy))*np.where(sh.contains(b,sh.points(xy)),-1.,1.)
    obj=tr.m.json.loads((ROOT/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    b=sh.union_all([sh.make_valid(tr.p.base.geo(f)) for f in obj['features'] if f['properties']['kind']=='covered'])
    a['trace']=sh.distance(b.boundary,sh.points(xy))*np.where(sh.contains(b,sh.points(xy)),-1.,1.)
    px,py=uv(p,q)
    for name,m in frames().items():a['fig73_'+name]=sample(m,px,py)
    return a
def run(ref=REF82):
    newest(ref)
    a=compare(queries())
    a.to_csv(P82/('map_'+ref[:9]+'.csv'),index=False,float_format='%.8f')
    print(a[a.id.str.startswith('segment')|a.id.isin(['B0006','B0007','B0013','B0025','Tow-0001','Tow-0002','T01','T02','T03'])][['id','caption','trace','u18_min','u18_max','sc_km','recent_km','armada_published','armada_all_speeds','dec_km','added_diff']].round(2).to_string(index=False))
if __name__=='__main__':run(*sys.argv[1:])
