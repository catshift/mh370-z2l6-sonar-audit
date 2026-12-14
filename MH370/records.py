"""Extract two existing display masks and a schematic map trace for records lookup. No navigation use."""
from pathlib import Path
import json,csv,math
root=Path(__file__).resolve().parent
def index(path):
    with (root/path).open(encoding='utf-8-sig',newline='') as h:
        return {row['id']:row for row in csv.DictReader(h)}
def build():
    points=index('phase17/points.csv')
    audit=index('phase6/void_audit.csv')
    masks={f['properties']['id']:f for f in json.loads((root/'phase6/voids.geojson').read_text(encoding='utf8'))['features']}
    out=[]
    for key,layer in [('B0006','Go Phoenix'),('B0025','Dong Hai Jiu 101')]:
        p=points[key];r=audit[key];f=masks[key];a=f['properties']
        assert a['x']==float(p['lon'])==float(r['x']) and a['y']==-float(p['south'])==float(r['y'])
        assert math.isclose(a['km2'],float(r['km2']),abs_tol=1.e-6)
        a.update(nearby_layer=layer,native_pixel_center_m=round(float(r['native_clear_m']),2),
                 request='Check line footprints, navigation, shadow/quality masks, later infill and review status.',
                 caution='Archive lookup only. Actual survey quality unknown. No wreck identified.',
                 source='phase6/voids.geojson + phase6/void_audit.csv')
        out.append(f)
    assert float(points['weekB']['lon'])==93.04 and float(points['weekB']['south'])==34.56
    out.append({'type':'Feature','properties':{'id':'weekB','kind':'Schematic trace, 2018 Site 1 Area 1 near Area 2',
        'request':'Compare weekly reports 6 to 11, especially 9 and 10, line overlap and processing revisions.',
        'caution':'Kilometre-scale registration uncertainty. No gap width or wreck inferred.',
        'source':'phase15/REPORT.md','aligned_lon':93.04,'aligned_lat':-34.56},
        'geometry':{'type':'LineString','coordinates':[[92.93,-34.66],[93.16,-34.48]]}})
    return dict(type='FeatureCollection',name='MH370_archive_lookup_only',features=out)
if __name__=='__main__':
    (root/'records.geojson').write_bytes((json.dumps(build(),ensure_ascii=False,separators=(',',':'))+'\n').encode('utf8'))
