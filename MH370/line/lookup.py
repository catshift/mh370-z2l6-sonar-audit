"""One row per cross-line pair. Do not treat a midpoint as a target or a logged fish position."""
import csv,json
from pathlib import Path
R=Path(__file__).resolve().parent.parent
def read(path):
    with (R/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def build():
    info={r['id']:r for r in read('phase82/index.csv')}
    clip={r['id']:r for r in read('phase100/cases.csv') if r['case']=='axis'}
    blocks={r['block']:r for r in read('phase85/lookup.csv')}
    pairs=[]
    for d in read('phase85/distances.csv'):
        b=d['block'];h=blocks[b]
        north=float(h['fromN'])+float(h['s'])-float(d['s'])
        v=[info[d[u]] for u in 'ab'];t=[clip[d[u]] for u in 'ab']
        assert all(r['block']==b and r['pair']==v[0]['pair'] for r in v+t)
        assert [r['side'] for r in t]==['NW','SE']
        q=dict(vessel='Go Phoenix',plan='Z2L6',also_check='Z2L4 Z2L8',block=int(b),pair=int(v[0]['pair']),
            km_from_N_approx=round(north,1),mid_lon=round(float(d['x']),6),mid_lat=round(float(d['y']),6),
            line_basis='map' if d['L6_m'] else 'interpolated',
            abs_offset_m=round(abs(float(d['L6_m'] or d['linear_m'])),1),
            work_map={'1':'GP-040 p83 partial','2':'outside both GP maps'}.get(b,'GP-036 p74'),
            full_km2=round(sum(float(r['km2']) for r in v),7),
            within600_km2=round(sum(float(r['km2']) for r in t),7))
        for r,s in zip(v,t):
            tag=s['side']
            q[tag]=r['id']
            q[tag+'_lon']=round(float(r['centroid_x']),6)
            q[tag+'_lat']=round(float(r['centroid_y']),6)
            q[tag+'_cells']=int(r['pixels'])
            q[tag+'_cells600']=int(s['pixels'])
        q['use']='archive index only'
        pairs.append(q)
    assert [p['pair'] for p in pairs]==list(range(1,16))
    assert sum(p['line_basis']=='map' for p in pairs)==7
    assert sum(p['NW_cells']+p['SE_cells'] for p in pairs)==119486
    assert sum(p['NW_cells600']+p['SE_cells600'] for p in pairs)==57446
    return pairs
def export():
    rows=build()
    with (R/'line/pairs.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)
    result=dict(type='FeatureCollection',name='Go Phoenix Z2L6 approximate pair midpoints for archive lookup',
        attribution="Derived from Geoscience Australia MH370 Phase 2 (2018, Governments of Australia, Malaysia and the People's Republic of China, CC BY 4.0) and historical GP work maps. See RECORDS.md.",
        features=[dict(type='Feature',id=p['pair'],properties=p,
            geometry=dict(type='Point',coordinates=[p['mid_lon'],p['mid_lat']])) for p in rows])
    (R/'line/pairs.geojson').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf8',newline='\n')
if __name__=='__main__':export()
