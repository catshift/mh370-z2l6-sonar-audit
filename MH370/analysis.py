"""MH370 timing geometry and historical coverage check. Run with Python 3, numpy, scipy, pyproj, shapely>=2 and matplotlib."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,least_squares
from pyproj import Geod,Transformer
import shapely as sh
from shapely.ops import transform,unary_union
from shapely.geometry import shape,LineString,Polygon,Point,mapping
from shapely import make_valid
import os
os.chdir(Path(__file__).resolve().parent)
# Ashton et al. doi:10.1017/S037346331400068X, eq. 1, Tables 2-4 and 6, section 3.3.
G=np.array([-2368.8,4881.1,-3342.0])
S=np.array([[18145.1,38067,1206.3],[18152.1,38064,1159.7],[18159.5,38061.3,1033.8],[18167.2,38058.3,837.2],[18177.5,38051.7,440],[18178.4,38050.8,390.5]])
S+=np.array([63,65,87,82,60,-31])[:,None]*np.array([[.00189,-.00092,-.00148],[.002,-.00077,-.02422],[.00212,-.00076,-.04531],[.00211,-.00096,-.06331],[.0016,-.00151,-.08188],[.00150,-.00158,-.08321]])
obs=np.array([11500,11740,12780,14540,18040,18400])
dt=(np.array([0,3600,7200,10800,16200,16800])+[63,65,87,82,60,-31])
hours=(dt[-1]-dt)/3600
xyz=Transformer.from_crs(4979,4978,always_xy=True)
geod=Geod(ellps='WGS84')
def error(lon,lat,ft,i=-1):
    A=np.array(xyz.transform(lon,lat,np.asarray(ft)*.3048)).T/1000
    return 2e6/299792.458*(np.linalg.norm(S[i]-G,axis=-1)+np.linalg.norm(S[i]-A,axis=-1))-495679-obs[i]
def arc(lat,ft=40000,offset=0):
    return brentq(lambda lon:error(lon,lat,ft)-offset,80,110)
def fit(lat,ft,factor):
    lon=arc(lat,ft)
    def evaluate(p,report=False):
        # Backtrack along one geodesic. Ground speed during last interval scaled by factor.
        head,speed=p
        lengths=(hours-(1-factor)*np.minimum(hours[4],hours))*speed*1852
        x,y,_=geod.fwd(np.full(6,lon),np.full(6,float(lat)),np.full(6,head),lengths)
        res=error(x,y,np.array([35000]*5+[ft]),slice(None))[:5]
        return (res,x,y) if report else res
    r=least_squares(evaluate,[0,460],bounds=([-45,350],[45,550]))
    e,x,y=evaluate(r.x,True)
    return [lat,ft,factor,lon,r.x[1],(r.x[0]+180)%360,x[0],y[0],np.sqrt(np.mean(e*e)),*e]
proj='+proj=laea +lat_0=-34.5 +lon_0=93.5 +datum=WGS84 +units=km'
xy=Transformer.from_crs(4326,proj,always_xy=True).transform
ll=Transformer.from_crs(proj,4326,always_xy=True).transform
def get(file):
    return json.loads(Path(file+'.geojson').read_text(encoding='utf8'))['features']
def geo(f):
    a=transform(xy,shape(f['geometry']))
    return a if a.is_valid else make_valid(a)
def box(s,n,w=89,e=99):
    x=np.linspace(w,e,201)
    return Polygon([xy(i,s) for i in x]+[xy(i,n) for i in x[::-1]])
def line(ft=40000):
    return LineString([xy(arc(z,ft),z) for z in np.linspace(-38,-31,701)])
def parts(a):
    return sorted([p for p in sh.get_parts(a) if p.area>0],key=lambda p:-p.area)
def write(name,cols,rows):
    with open(name+'.csv','w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f); w.writerow(cols.split()); w.writerows([[round(float(v),5) for v in row] for row in rows])
if __name__=='__main__':
    A=geo(get('atsb-2014-2017-all-coverage')[0])
    B=unary_union([geo(f) for f in get('oi-2018-coverage-traced') if f['properties']['kind']=='covered'])
    print('areas',A.area,B.area)
    area=box(-36,-33)
    L=line()
    print('arc',[(z,round(arc(z),4),round(arc(z,0),4)) for z in [-33,-34,-35,-36]])
    U=A.union(B).intersection(box(-36.7,-32.3))
    M=U.buffer(2)
    print('fits')
    fits=[fit(z,h,f) for h in (20000,40000,0) for f in [1,.90] for z in np.arange(-32.,-39.01,-.25)]
    for r in fits[:29:4]: print(np.round(r,2))
    write('timing','latitude final_ft final_speed_ratio longitude speed_knots final_forward_track_deg lon1941 lat1941 rms_us err1941 err2041 err2141 err2241 err0011',fits)
    rows=[]
    for h in [40000,20000,0]:
        l=line(h)
        for nm in [15,25,35]:
            strip=l.buffer(nm*1.852).intersection(area)
            gap=strip.difference(U)
            robust=strip.difference(M)
            rows.append([h,nm,strip.area,gap.area,100*gap.area/strip.area,robust.area])
            print(np.round(rows[-1],2))
            if nm==25 and h==40000:
                for p in parts(gap)[:8]:
                    print('gap',round(p.area,2),np.round(transform(ll,p).bounds,4),round(p.distance(L),2))
                for p in parts(robust)[:4]:
                    print('margin',round(p.area,2),np.round(transform(ll,p).bounds,4),round(p.distance(L),2))
    write('coverage','reference_ft width_each_side_nm band_km2 outside_km2 outside_pct outside_with_2km_margin_km2',rows)
