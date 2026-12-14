"""Verify 70 rows against GA tables 1–4 and georeference the four browse-image footprints.
Numbered checks are visible markers, chosen without targeting drift predictions.
"""
from pathlib import Path
import sys,re,hashlib
import numpy as np,pandas as pd
import shapely as sh,pyproj
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
SRC='https://web.archive.org/web/20170818133918id_/https://www.atsb.gov.au/media/5773373/mh370_satellite-imagery-geoscienceaust-report.pdf'
SHA='1812498a5735463293cc125a3b7d964d823d2d581100af337d8650e1254220bd'
def verify():
    import requests,pymupdf
    path=ROOT.parent/'tmp'/'pdfs'/'ga-phr.pdf'
    if not path.is_file():
        path.parent.mkdir(exist_ok=True,parents=True)
        r=requests.get(SRC,timeout=240);r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==SHA
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with pymupdf.open(path) as d:
        assert len(d)==51
        for i,page in enumerate([13,14,16,17],1):
            image=d[page].get_image_info(xrefs=True)[0]
            jpeg=d.extract_image(image['xref'])
            (CACHE/(f"map{i}."+jpeg['ext'])).write_bytes(jpeg['image'])
        tables=pd.read_csv(ROOT/'tables.csv')
        for i,pages in enumerate([(13,14),(15,),(16,17),(18,19)],1):
            text=' '.join(' '.join(d[j].get_text().split()) for j in pages)
            rows=tables[tables.scene==i]
            for a in rows.itertuples():
                line=f'{a.object}{"^" if a.french else ""} {a.printed_lat:g} {a.printed_lon:g} {a.pixels} {a.m2} {a.rating}'
                pattern=rf'\b{a.object}'+(r'\^' if a.french else '')+r' ([-0-9.]+) ([-0-9.]+) '+f'{a.pixels} {a.m2} {a.rating}'+r'\b'
                m=re.search(pattern,text)
                if m is None or list(map(float,m.groups()))!=[a.printed_lat,a.printed_lon]:raise ValueError((line,text[:260]))
        print('verified SHA and',len(tables),'rows')
def objects():
    t=pd.read_csv(ROOT/'tables.csv')
    assert len(t)==70 and t['swap'].sum()==1 and (t['swap']==(t.printed_lat>90)).all()
    t['lat']=np.where(t['swap'],t.printed_lon,t.printed_lat)
    t['lon']=np.where(t['swap'],t.printed_lat,t.printed_lon)
    assert t.lon.between(90,92).all() and t.lat.between(-36,-34).all()
    assert t[t.rating==5].groupby('scene').size().to_dict()=={1:1,3:2,4:9}
    return t
# Approximate corners of visible swath including clouds. Where clipped, keep the printed edge.
corners={
    1:[(4,35),(675,0),(675,827),(2,858)],
    2:[(0,26),(674,0),(674,774),(0,793)],
    3:[(2,0),(706,1),(708,856),(1,853)],
    4:[(5,5),(722,27),(724,858),(24,832)]}
# Some labels cover one another. Do not use ambiguous points as controls.
anchors={
    1:dict(enumerate([(245,178),(234,264),(248,211),(263,211),(309,59),(331,181),(411,245),(404,400),(485,240),(501,247),(334,168)],1)),
    2:dict(enumerate([(608,186),(645,210),(305,382),(273,671),(113,357),(108,334),(173,68),(156,769),(148,764),(290,478),(198,109),(229,411)],1)),
    3:dict(enumerate([(386,7),(67,72),(493,270),(521,268),(465,55),(476,388),(233,538),(599,489),(525,625),(376,680),(357,694)],1)),
    4:{1:(43,12),6:(507,190),7:(429,165),8:(504,216),12:(73,289),14:(126,284),15:(223,277),16:(255,279),
       17:(275,347),19:(283,360),20:(255,401),21:(243,449),22:(216,453),26:(279,512),27:(235,529),
       28:(197,518),29:(358,565),30:(120,563),31:(151,647),32:(549,604),33:(687,725),36:(153,701)}}
metric=pyproj.Transformer.from_crs(4326,'+proj=aeqd +lat_0=-35 +lon_0=91 +datum=WGS84 +units=m',always_xy=True)
def xy(lon,lat):
    a,b=metric.transform(lon,lat)
    return np.asarray(a)*.001,np.asarray(b)*.001
def ll(x,y):
    return metric.transform(np.asarray(x)*1000,np.asarray(y)*1000,direction='INVERSE')
def project(i,keys=None):
    ref=objects().query('scene==@i').set_index('object')
    if keys is None:keys=list(anchors[i])
    X=np.array([[*anchors[i][k],1] for k in keys],float)
    Y=ref.loc[keys,['lon','lat']].to_numpy()
    A=np.linalg.lstsq(X,Y,rcond=None)[0]
    return lambda uv:np.column_stack((np.asarray(uv),np.ones(len(uv))))@A
def patches():
    return {i:sh.Polygon(np.column_stack(xy(*project(i)(cs).T))) for i,cs in corners.items()}
def register():
    t=objects()
    out=[]
    for i,poly in patches().items():
        q=t[t.scene==i]
        a=anchors[i]
        p=project(i)
        ix=np.array(list(a))
        ref=q.set_index('object').loc[ix,['lon','lat']].to_numpy()
        fit=p(list(a.values()))
        test=np.array([project(i,[k for k in ix if k!=j])([a[j]])[0] for j in ix])
        def error(r):return np.hypot(*(np.array(xy(*r.T))-np.array(xy(*ref.T))))*1000
        for j,k in enumerate(ix):
            out.append(dict(scene=i,object=k,u=a[k][0],v=a[k][1],fit_m=error(fit)[j],leaveout_m=error(test)[j],
                            measured_lon=ref[j,0],measured_lat=ref[j,1],held_lon=test[j,0],held_lat=test[j,1]))
        points=sh.points(*xy(q.lon,q.lat))
        print(i,'area',round(poly.area,2),'inside',sh.contains(poly,points).sum(),len(q),'median, max m',np.percentile(error(test),[50,100]).round(2))
    u=pd.DataFrame(out)
    u.to_csv(ROOT/'registration.csv',index=False,float_format='%.8f')
    print(u.nlargest(4,'leaveout_m')[['scene','object','leaveout_m']])
    print(u.query('scene==2 and object==12').to_string(index=False))
if __name__=='__main__':
    if 'verify' in sys.argv:verify()
    register()
