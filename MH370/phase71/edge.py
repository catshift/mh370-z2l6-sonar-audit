"""Test for exterior connectivity and nominal vessel-buffer dependence at the map scale."""
from update import *
from scipy.ndimage import label
from scipy.spatial import cKDTree
import pyproj
from rasterio.features import shapes
from affine import Affine
import shapely,json
def run(ref=REF):
    memo=dict(np.load(C/f'ship_{ref[:9]}.npz'))
    d=pd.read_csv(P71.parent/'phase66'/'cells.csv').query("case=='either'").copy()
    base=((~d.cap)&(~d.trace)&(d.frac==0)&(~d.inside|(d.paint==0))).to_numpy()
    a=d[base].copy().reset_index(drop=True)
    g=dict(np.load(P71.parent/'phase65'/'.cache'/'grid.npz'))
    key=g['j']*1200+g['i']
    ids=np.searchsorted(key,(a.j*1200+a.i))
    assert np.allclose(g['x'][ids],a.x)
    print(len(a),a.a.sum(),flush=True)
    v=tr.common()
    f,ins=tr.principal()
    # Free must remain blank in all three maps. Do not clip at a flight envelope.
    proxy=v['caption']|v['traced']|(f&ins&(tr.m.Y< -33))|(v['frac']>0.)
    ij=a.j.to_numpy(),a.i.to_numpy()
    assert not proxy[ij].any()
    for k,st in [(4,np.array([[0,1,0],[1,1,1],[0,1,0]])),(8,np.ones((3,3)))]:
        cc,n=label(~proxy,structure=st)
        boundary=np.unique(np.r_[cc[0],cc[-1],cc[:,0],cc[:,-1]])
        a['exterior'+str(k)]=np.isin(cc[ij],boundary)
    t=pyproj.Transformer.from_crs(4979,4978,always_xy=True)
    def xyz(x,y):return np.column_stack(t.transform(x,y,x*0))
    points=xyz(a.x,a.y)
    def dist(name,mask):
        a[name]=cKDTree(xyz(tr.m.X[mask],tr.m.Y[mask])).query(points)[0]/1000.
    dist('earlykm',v['frac']>0.)
    dist('capkm',v['caption'])
    dist('tracekm',v['traced'])
    dist('chartkm',f&ins&(tr.m.Y< -33))
    ship=pd.concat([tr.raw(j) for j in (1,2,3,5)])
    for name,w in [('near_ship',ship),('near_slow',ship[ship.kts<=6.5])]:
        a[name]=cKDTree(xyz(w.lon,w.lat)).query(points)[0]/1000
    counts=[]
    for m,q in memo.items():
        a[m]=~q[ids]
        counts.append(dict(mode=m,n=(~q[ids]).sum(),left_km2=a.a[~q[ids]].sum()))
    a['no8']=a['all_speeds_8.0']
    z=np.zeros_like(proxy);z[ij]=1
    cc,_=label(z,np.ones((3,3)))
    a['cluster']=cc[ij]
    tag=ref[:9]
    b=[]
    for ix,h in a.groupby('cluster'):
        w=h.a/h.a.sum()
        b.append(dict(cluster=ix,n=len(h),area=h.a.sum(),x=w@h.x,y=w@h.y,arc=w@h.arc,near=h.arc.min(),far=h.arc.max(),
           exterior4=h.exterior4.sum(),exterior8=h.exterior8.sum(),outside=h.a[~h.inside].sum(),no8=h.a[h.no8].sum(),
           nearship=h.near_ship.min(),dist_ga=h.earlykm.min(),dist_cap=h.capkm.min(),dist_trace=h.tracekm.min()))
    b=pd.DataFrame(b).sort_values('area',ascending=False)
    for name,table in [('clusters',b),('screen',pd.DataFrame(counts)),('positions',a)]:
        table.to_csv(P71/f'{name}_{tag}.csv',index=False,float_format='%.8f')
    print(b.head(5).round(3).to_string(index=False))
    print('totals',a[['exterior4','exterior8','no8','inside']].sum().to_dict(),a.arc.agg(['min','max']).to_dict(),flush=True)
    print(pd.DataFrame(counts).round(2).to_string(index=False))
if __name__=='__main__':run(*sys.argv[1:])
