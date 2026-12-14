"""Small local map data. Outputs are projections for display, not new survey data."""
from pathlib import Path
import json,numpy as np,pandas as pd
import shapely as sh
from shapely.geometry import mapping,shape
from shapely.geometry.polygon import orient
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
def load(s):return json.loads((BASE/s).read_text(encoding='utf-8'))
def table(s):return pd.read_csv(BASE/s)
def vec(s):return load(s)['features']
def simple(g,tol=.0005):
    g=g.simplify(tol,preserve_topology=True)
    if g.geom_type=='Polygon':g=orient(g,sign=-1.)
    if g.geom_type=='MultiPolygon':g=sh.MultiPolygon([orient(x,sign=-1.) for x in g.geoms])
    z=mapping(g)
    def cast(a):return [cast(x) for x in a] if isinstance(a,(list,tuple)) else round(a,6)
    return dict(type=z['type'],coordinates=cast(z['coordinates']))
def arcs():
    a=table('phase10/arc_deltas.csv')
    g={}
    for k in ['ga','lon_0','lon_20000','lon_40000']:
        g[k]=simple(sh.LineString(np.c_[a[k],-a.s]),.00008)
    return g
def main():
    meta=load('atlas/bounds.json')
    meta.update(arcs())
    for f in vec('phase12/diagram.geojson'):
        meta[f['properties']['name']]=simple(shape(f['geometry']),.0002)
    s=sh.union_all([shape(f['geometry']) for f in vec('phase2/oi-2018-coverage-traced.geojson') if f['properties']['kind']=='covered'])
    meta['trace']=simple(s,.00025)
    c=table('phase17/points.csv')
    audit={}
    for file in ['phase6/void_audit.csv','phase10/gaps_audit.csv','phase10/verified25.csv']:
        for u in table(file).itertuples():
            id=u.full_id if file.endswith('25.csv') else u.id
            if id not in audit:
                audit[id]=dict(clear=round(u.native_clear_m,1),km2=round(u.km2,4),depth=round(u.depth_m) if np.isfinite(u.depth_m) else None,
                       slope=round(u.slope_p90,1) if np.isfinite(u.slope_p90) else None)
    assert set(audit)==set(meta['tiles'])
    outline={}
    for file in ['phase6/voids.geojson','phase10/gaps.geojson','phase10/residual25.geojson']:
        for f in vec(file):
            id=f['properties']['id']
            if file.endswith('25.geojson'):
                v=table('phase10/verified25.csv')
                id=v.loc[v.id==id,'full_id'].item()
            if id not in outline:outline[id]=simple(shape(f['geometry']),.000017)
    assert set(outline)==set(audit)
    meta['outline']=outline
    links=table('phase17/bridge_direct.csv.gz').query("group=='any'").set_index('id')
    angles=table('phase17/bridge_finebend.csv.gz').query("group=='south11'").set_index('id')
    q=table('phase17/nearest.csv.gz').query("km==0 and hold=='last' and end==1 and cap==10")
    far=q.pivot(index='id',columns='subset',values='dist')
    points=[]
    extras=['weekB','slashA10','slashB10','A80','A83','slope34','west1a','west1b','east1']
    for t in c.itertuples():
        k=t.id
        if k not in audit and k not in extras:continue
        p=dict(id=k,x=round(t.lon,7),y=round(-t.south,7),direct=bool(links.loc[k,'passed1']>0),
            near=round(far.loc[k,'broad'],3),fast=round(far.loc[k,'fast'],3),six=round(far.loc[k,'six'],3),
            turn=int(angles.loc[k,'smallest1']) if k in angles.index else None)
        if k in audit:p.update(audit[k])
        points.append(p)
    meta['points']=points
    # Only show actual sample coordinates, including repeated parameters, never a KDE.
    z=table('phase17/cross_tail.csv.gz').query('residual')
    for k,a in [('faster',z[z.rule<2]),('slower',z[z.stable])]:
        meta[k]=np.round(a[['x','y']].to_numpy(),6).tolist()
    assert len(meta['slower'])==1185 and len(meta['faster'])==784
    a=table('phase17/cross.csv').query('stamp==0').set_index('subset')
    assert len(meta['faster'])==a.loc['fast','residual']
    for p in points:
        if p['id'] in outline:
            x,y=p['x'],p['y']
            assert shape(outline[p['id']]).distance(sh.Point(x,y))<.00005
    dest=HERE/'data.js'
    dest.write_text('const study = '+json.dumps(meta,separators=(',',':'),allow_nan=False)+';\n',encoding='utf8')
    print('Verified',len(points),'points,',len(audit),'tiles,',dest.stat().st_size,'bytes.')
if __name__=='__main__':main()
