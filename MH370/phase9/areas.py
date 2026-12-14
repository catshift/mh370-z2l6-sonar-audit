"""Reconcile 2014 daily map polygons to area and effort from Tables 10,12,14,16–18 of ATSB."""
from pathlib import Path
import sys,re,hashlib
from collections import defaultdict
from datetime import date,timedelta
import numpy as np,pandas as pd
import pymupdf
import shapely as sh
from shapely.geometry import shape,Polygon
from pyproj import Geod
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache'
CACHE.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent))
from ga_public import features
START=date(2014,3,8)
GEOD=Geod(ellps='WGS84')
PDF=ROOT.parent/'tmp/pdfs/ops-archived.pdf'
def log():
    assert hashlib.sha256(PDF.read_bytes()).hexdigest()=='bb6ccea27d83d42caeaea2dfaad9c8b0b8e9e12c7e75c103fbf0e09628509bf3'
    rows=[]
    with pymupdf.open(PDF) as doc:
        for table,pg,n in [(10,32,2),(12,33,8),(14,37,7),(16,40,5),(17,41,10),(18,42,11)]:
            raw=' '.join(doc[pg-1].get_text().split()).replace('- Apr- ','-Apr-').replace('/ 4 9 9','/4 9 9').replace('/ 8 13 9','/8 13 9')
            # Zeros on March 25 and March 27 carry superscript footnotes 17 and 18.
            pattern=r'(\d{1,2})-(Mar|Apr)-14 (.*?) (\d{2,3},\d{3}|017|018|0) ((?:\d+/)*\d+|N/A) (\d+) (\d+)(?: |$)'
            data=re.findall(pattern,raw)
            assert len(data)==n,(pg,len(data),n)
            for d,m,_,km,steps,plane,ship in data:
                dt=date(2014,3 if m=='Mar' else 4,int(d))
                ss=[float(t) for t in steps.split('/')] if steps!='N/A' else [np.nan]
                if km in ('017','018'):km='0'
                rows.append(dict(day=(dt-START).days+1,date=dt.isoformat(),area=int(km.replace(',','')),spacing=steps,
                    min_nm=min(ss),max_nm=max(ss),aircraft=int(plane),ships=int(ship),table=table,page=pg))
    data=pd.DataFrame(rows)
    a,b=data[data.day==27].drop(columns=['table','page']).to_dict('records')
    assert a==b
    data=data.drop_duplicates('day')
    assert data.day.tolist()==list(range(11,53))
    assert data.loc[data.area==0,'day'].tolist()==[18,20,51]
    return data.reset_index(drop=True)
def parts():
    a=features('Search_And_Rescue_Search_Area2014')
    rows=defaultdict(list)
    for k in a:
        name=k['properties']['Name']
        j=int(re.match('D([0-9]+)',name)[1])
        p=shape(k['geometry'])
        assert p.geom_type=='Polygon' and p.is_valid and len(p.interiors)==0
        rows[j].append((k['properties']['FID'],name,p))
    assert len(a)==387 and set(range(11,53))-set(rows)=={14,18,51}
    return rows
def measure(p,linear=True):
    if p.is_empty:return 0.
    if linear:p=sh.segmentize(p,.025)
    return abs(GEOD.geometry_area_perimeter(sh.orient_polygons(p))[0])/1.e6
def via_geodesic(c):
    a=np.array(c.exterior.coords)
    x,y=a[:,0],a[:,1]
    b,_,d=GEOD.inv(x[:-1],y[:-1],x[1:],y[1:])
    v=[]
    for p,w1,w2,m in zip(a[:-1],x[1:],y[1:],d):
        v.append(p)
        n=int(m/2400.)
        if n>0:v+=GEOD.npts(*p,w1,w2,n)
    return sh.make_valid(Polygon(v).buffer(0))
def daily(curve=False):
    return {k:sh.union_all([via_geodesic(p) if curve else p for _,_,p in a]) for k,a in parts().items()}
def summary():
    table=log()
    pp=parts();a=daily();b=daily(True)
    geo=[];info=[];dup=[];prev={}
    for d in range(11,53):
        polys=pp[d];f=table.iloc[d-11]
        pieces=[]
        for fid,s,p in polys:
            part=measure(p)
            pieces.append(part)
            key=sh.normalize(p).wkb
            if key in prev:dup.append(dict(day=d,fid=fid,other=prev[key][0],other_day=prev[key][1],area=part))
            else:prev[key]=[fid,d]
            geo.append(dict(day=d,fid=fid,title=s,linear_km2=part,geodesic_km2=measure(p,False),vertices=len(p.exterior.coords)))
        u=a.get(d,Polygon());v=b.get(d,Polygon())
        area=measure(u)
        info.append(dict(day=d,n=len(polys),sum=sum(pieces),union=area,geodesic=measure(v),lost=sum(pieces)-area,
               ratio=area/f.area if f.area>0 else np.nan,diff=area-f.area,
               xor=measure(sh.symmetric_difference(u,v)),
               largest=max(pieces) if pieces else 0,smallest=min(pieces) if pieces else 0))
    q=table.merge(pd.DataFrame(info),on='day')
    q.to_csv(ROOT/'daily.csv',index=False,float_format='%.6f')
    pd.DataFrame(geo).to_csv(ROOT/'polygons.csv',index=False,float_format='%.6f')
    pd.DataFrame(dup,columns=['day','fid','other','other_day','area']).to_csv(ROOT/'duplicates.csv',index=False,float_format='%.6f')
    print(q[['day','date','area','n','sum','union','geodesic','ratio','lost']].round(2).to_string(index=False))
    print(len(dup),q.area.sum(),q['sum'].sum(),q.union.sum(),q.geodesic.sum())
    sums=[]
    def compare(x,y):
        return [np.corrcoef(x,y)[0,1],np.mean(abs(x-y)),np.median(abs(x-y))]
    for i in range(-5,6):
        c=q[['day','union']].assign(day=q.day+i).merge(q[['day','area']],on='day')
        cc,mean,median=compare(c.union,c.area)
        sums.append(dict(map_offset=i,n=len(c),correlation=cc,mean_abs=mean,median_abs=median))
    pd.DataFrame(sums).to_csv(ROOT/'alignment.csv',index=False,float_format='%.6f')
if __name__=='__main__':summary()
