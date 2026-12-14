"""Timestamped public CAPTION ship fixes, not AUV paths. Do not bridge missing data."""
from regions import *
import json,io,zipfile,hashlib,requests,re
import xml.etree.ElementTree as ET
URL={"early1.zip":"https://www.mh370-caption.net/wp-content/uploads/Armada-78-06-2025-02-08-to-2025-03-06-Phase1.zip","early2.zip":"https://www.mh370-caption.net/wp-content/uploads/ARMADA-78-06-Phase-2-2025-03-06-to-2025-04-08-MH370-CAPTION.net_.kml_.zip","early3.zip":"https://www.mh370-caption.net/wp-content/uploads/ARMADA-86-05-Phase-3-2025-12-30-to-2026-01-23-MH370-CAPTION.net_.kml_.zip","track.kml":"https://raw.githubusercontent.com/trise5631/trise5631.github.io/b296bbc57e0805ee1c679efa062945dd9c5344af/tracking_MH370-CAPTION.net.kml","search.zip":"https://www.mh370-caption.net/wp-content/uploads/Search-areas.kmz_.zip","alt.geojson":"https://mh370map.com/data/search_areas.geojson"}
HASH={'early1.zip':'3bbff3012bfd158318747d5437495bdad2ed9653e48a5109e0b7ac380d3ae2d6',
   'early2.zip':'368eddd3c4be73a2d69c6b5406543cb480ded3cf8a9d5f8e9aac43a301b79fa8',
   'early3.zip':'d56421671fca553786319af76fc1aecd77d7399956ec3ea85b947bb3f9a7df62',
   'track.kml':'1464cdb45e3afdf2ab570884b1faf1ac887cb1a16214aa08bde44045447c756e',
   'search.zip':'946167093c4fadfe3fdbbf2d4c00794b16407092c316c7f0aef9ffb0ffdb3969',
   'alt.geojson':'0eedfc253516d7ba29d767fc98cb610015adf80795ced74b446091374b2e3370'}
END=pd.Timestamp('2026-12-12 19:00Z')
def get(k):
    f=CACHE/k
    if not f.is_file():
        r=requests.get(URL[k],timeout=90);r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==HASH[k],f'Upstream {k} changed since 2026-12-12'
        f.write_bytes(r.content)
    doc=f.read_bytes()
    assert hashlib.sha256(doc).hexdigest()==HASH[k]
    return doc
def marks(k):
    b=get(k)
    while b.startswith(b'PK'):
        z=zipfile.ZipFile(io.BytesIO(b))
        names=[k for k in z.namelist() if k.lower().endswith(('.kmz','.kml')) and not k.startswith('__')]
        assert len(names)==1
        b=z.read(names[0])
    return ET.fromstring(b).findall('.//{*}Placemark')
def coords(a):
    s=a.findtext('.//{*}coordinates')
    return np.array([list(map(float,k.split(',')[:2])) for k in s.split()])
@lru_cache(None)
def capline(i):
    a=marks('search.zip')[i]
    assert a.find('.//{*}LineString') is not None
    p=coords(a)
    assert not np.allclose(p[0],p[-1])
    return sh.LineString(points(*p.T))
@lru_cache(None)
def alt(group):
    fs=json.loads(get('alt.geojson'))['features']
    return sh.union_all([sh.make_valid(base.geo(f)) for f in fs if f['properties']['group']==group])
def stream(k,phase):
    rows=[]
    for m in marks(k):
        name=m.findtext('.//{*}name')
        t=m.findtext('.//{*}when')
        if not name or not re.match(r'\d{4}-\d{2}-\d{2} ',name):continue
        when=pd.Timestamp(name[:17])
        if t is not None:assert pd.Timestamp(t)==when
        v=coords(m)
        assert len(v)==1
        rows.append([when,*v[0]])
    df=pd.DataFrame(rows,columns=['utc','lon','lat'])
    assert df.utc.is_unique and df.utc.is_monotonic_increasing,k
    df['leg']=phase
    df['dt']=df.utc.diff().dt.total_seconds()/3600.
    x,y=df.lon.values,df.lat.values
    df['step']=np.r_[np.nan,GEOD.inv(x[:-1],y[:-1],x[1:],y[1:])[2]/1852.]
    df['space']=df.dt>(.501 if phase==4 else 1.001)
    df['kts']=(df.step/df.dt).where(~df.space)
    df['inbox']=df.lon.between(88.,99.)&df.lat.between(-38,-31)
    df['s']=np.nan;df['r']=np.nan
    b=df.loc[df.inbox]
    df.loc[df.inbox,'s'],df.loc[df.inbox,'r']=arc.offset(b.lon.values,b.lat.values)
    return df
@lru_cache(None)
def ships():
    a=pd.concat([stream(k,i) for i,k in enumerate(['early1.zip','early2.zip','early3.zip','track.kml'],start=1)],ignore_index=True)
    return a
def dec():
    a=ships()
    return a.loc[(a.leg==4)&(a.utc>=pd.Timestamp('2026-12-06T00Z'))&(a.utc<=END)].copy()
# Snapshot https://mh370map.com/news/search-log at 19Z. Narrative on Dec 9 says 16 NM.
LOG={6:(77,35.22,92.02),7:(49,35.86,91.39),8:(30,35.42,91.25),9:(41,35.61,91.02),
     10:(12,35.43,91.02),11:(36,35.66,91.02),12:(19,35.51,91.14)}
def run():
    d=ships();a=dec()
    assert a.inbox.all()
    out=[]
    for k,x in d.groupby('leg'):
        v=x.query('inbox')
        f=v.query('kts<4')
        out.append(dict(leg=k,n=len(x),first=x.utc.iloc[0],last=x.utc.iloc[-1],spacing_hr=x.dt.median(),
            max_gap_hr=x.dt.max(),skips=x.space.sum(),inbox=len(v),skips_box=v.space.sum(),n_low=len(f),
            r_min=f.r.min(),r_max=f.r.max(),s_min=f.s.min(),s_max=f.s.max()))
    q=pd.DataFrame(out)
    print(q.drop(columns=['first','last']).round(2).to_string(index=False))
    q.to_csv(ROOT/'ship_samples.csv',index=False,float_format='%.6f')
    daily=[]
    for day,x in a.groupby(a.utc.dt.day):
        first=x.iloc[0];last=x.iloc[-1]
        dist=GEOD.inv(first.lon,first.lat,last.lon,last.lat)[-1]/1852.
        path=x.step.iloc[1:].sum()
        log_n,log_s,log_x=LOG[day]
        diff=GEOD.inv(log_x,-log_s,last.lon,last.lat)[-1]/1000.
        daily.append(dict(day=day,n=len(x),from_utc=str(first.utc),to_utc=str(last.utc),
                    lon=last.lon,south=-last.lat,s_end=last.s,r_end=last.r,r_min=x.r.min(),r_max=x.r.max(),
                    s_min=x.s.min(),s_max=x.s.max(),skips=x.space.sum(),slow4=(x.kts<4).sum(),
                    distance=path,incl_first=x.step.sum(),net=dist,log_nm=log_n,log_south=log_s,log_lon=log_x,delta_km=diff))
    q=pd.DataFrame(daily)
    q.to_csv(ROOT/'ship_days.csv',index=False,float_format='%.6f')
    print(q[['day','n','slow4','distance','incl_first','net','log_nm','s_end','r_end','delta_km']].round(2).to_string(index=False))
    print('totals',len(a),a.step.iloc[1:].sum(),a.r.min(),a.r.max(),a.s.min(),a.s.max())
if __name__=='__main__':run()
