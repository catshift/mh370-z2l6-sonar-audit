"""Generate a local KML and scenario checks for historical mosaic gaps."""
from geodata import *
from proximity import arcline
from collections import defaultdict
def polygons():
    f=json.loads((HOME/'voids.geojson').read_text(encoding='utf8'))
    return {a['properties']['id']:shape(a['geometry']) for a in f['features']}
def selected():
    return pd.read_csv(HOME/'void_ranking.csv')
def kml():
    ns='http://www.opengis.net/kml/2.2'
    ET.register_namespace('',ns)
    def child(p,name,value=None,**kw):
        e=ET.SubElement(p,'{'+ns+'}'+name,**kw)
        if value is not None:e.text=str(value)
        return e
    k=ET.Element('{'+ns+'}kml')
    doc=child(k,'Document')
    child(doc,'name','MH370 | 公开声呐拼图缺测复核')
    child(doc,'description','Geoscience Australia 2014–2017 年公开 5 m 展示拼图的内部空白。图层与位置由本研究计算，未证实原始声呐是否缺失或后来是否复扫。不得按飞机位置使用。Source: Governments of Australia, Malaysia and the People’s Republic of China, 2018. CC BY 4.0.')
    for key,color in [('study','ff207eee'),('large','ff598104'),('other','ff917965'),('low','ffbc9849'),('mid','ff7a9f14'),('high','ff9c4a37')]:
        e=child(doc,'Style',id=key)
        ls=child(e,'LineStyle')
        child(ls,'color',color);child(ls,'width',2)
        ps=child(e,'PolyStyle');child(ps,'color','55'+color[2:])
    src=polygons()
    s=selected()
    def coords(f,a):child(f,'coordinates',' '.join(f'{x:.7f},{y:.7f},0' for x,y in a))
    def layer(name,visible=1):
        e=child(doc,'Folder');child(e,'name',name);child(e,'visibility',visible)
        return e
    for key,name,sel in [('study','01  历史覆盖查验样本',s.scenario),
                         ('large','02  其余稳定空白',s.passed&~s.scenario),
                         ('other','03  低于 100 m 或敏感',~s.passed)]:
        folder=layer(f'{name}  /  {sel.sum()} 处',int(key!='other'))
        for p in s[sel].itertuples():
            e=child(folder,'Placemark')
            child(e,'name',f'{p.id}  /  {p.km2:.3f} km²')
            child(e,'visibility',int(key!='other'))
            content=(f'只表示历史展示拼图空白。参照中心 {-p.y:.4f}°S，{p.x:.4f}°E。'
                     f'原生像素核查至最近可见像素约 {p.native_clear_m:.0f} m，换采样与连通规则的最小半径 {p.min_radius_m:.0f} m。'
                     f'按末次通信高度 0 / 2 万 / 4 万英尺算至第七弧约 {p.arc_0_nm:.1f} / {p.arc_20000_nm:.1f} / {p.arc_40000_nm:.1f} 海里。'
                     f'与 2018 年描图最近距离约 {p.OI18_nearest_km:.1f} km。描图误差、原始测线及后续补扫状态未确定。')
            child(e,'description',content)
            child(e,'styleUrl','#'+key)
            m=child(e,'MultiGeometry')
            for poly in sh.get_parts(src[p.id]):
                e0=child(m,'Polygon')
                child(e0,'tessellate',1)
                for i,ring in enumerate([poly.exterior,*poly.interiors]):
                    boundary=child(e0,'innerBoundaryIs' if i else 'outerBoundaryIs')
                    coords(child(boundary,'LinearRing'),ring.coords)
    arc=layer('04  第七弧高度情景')
    for ft,key in [(0,'low'),(20000,'mid'),(40000,'high')]:
        e=child(arc,'Placemark');child(e,'name',f'BTO 18,400 μs  /  {ft:,} ft')
        child(e,'styleUrl','#'+key)
        line=child(e,'LineString')
        child(line,'tessellate',1)
        coords(line,sh.transform(arcline(ft),base.ll,interleaved=False).coords)
    ET.indent(k)
    outfile=HOME/'voids.kml'
    ET.ElementTree(k).write(outfile,encoding='utf-8',xml_declaration=True)
    root=ET.parse(outfile).getroot()
    assert len(root.findall('.//{*}Placemark'))==43
    for tag in root.findall('.//{*}LinearRing/{*}coordinates'):
        t=tag.text.split()
        assert len(t)>=4 and t[0]==t[-1]
def scenarios():
    s=selected()
    rows=[]
    for latitude in [(33,36),(32,40)]:
        for altitude in [0,20000,40000]:
            for nm in [5,15,25]:
                for size in [100,150,200]:
                    for off1,off2 in [(0,0),(2,5),(5,10),(10,20)]:
                        q=s[s.passed&s.y.between(-latitude[1],-latitude[0])&(s[f'arc_{altitude}_nm']<=nm)&
                          (s.min_radius_m>=size)&(s.native_clear_m>=size)&(s.OI18_nearest_km>off1)&(s.ship25_nearest_km>off2)]
                        rows.append(dict(band=f'{latitude[0]}-{latitude[1]}',alt=altitude,nm=nm,radius=size,oi18_margin=off1,
                                         ship25_margin=off2,n=len(q),sqkm=q.km2.sum(),ids=' '.join(q.id)))
    df=pd.DataFrame(rows)
    df.to_csv(HOME/'void_scenarios.csv',index=False,float_format='%.6f')
    print(df.query('band=="33-36" and alt==40000 and radius==100 and nm==25').to_string(index=False))
    return df
if __name__=='__main__':kml();scenarios()
