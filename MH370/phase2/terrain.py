import os,json,numpy as np,pandas as pd,shapely as sh,rasterio as rio
from pathlib import Path
from pyproj import Transformer
from shapely.geometry import shape,Point,LineString
from shapely.ops import transform,unary_union
from rasterio.windows import Window
from scipy.ndimage import label
os.chdir(Path(__file__).resolve().parent)
def get(n):return json.load(open(n+'.geojson',encoding='utf8'))['features']
def geo(obj):
 g=shape(obj['geometry'])
 return g if g.is_valid else sh.make_valid(g)
A=geo(get('atsb-2014-2017-all-coverage')[0]);B=unary_union([geo(f) for f in get('oi-2018-coverage-traced') if f['properties']['kind']=='covered'])
contacts=get('ga_contacts');p=geo(get('check')[1])
fit=pd.read_csv('profiles.csv')
xy=Transformer.from_crs(4326,3857,always_xy=True).transform
ll=Transformer.from_crs(3857,4326,always_xy=True).transform
def project(lon,lat):
 return Transformer.from_crs(4326,f'+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=km',always_xy=True).transform
def local(name,obj,pad):
 x,y=obj.centroid.coords[0]
 to=project(x,y)
 q=transform(to,obj)
 D=sorted([(q.distance(transform(to,geo(z))),z['properties']['CONTACT_RE']) for z in contacts])
 M=transform(xy,obj)
 w,s,e,n=M.bounds
 fn=Path(name+'.npz')
 if not fn.exists():
  with rio.open(next(Path('.').glob('Southern*.tif'))) as src:
   i,j=src.index(w-pad,n+pad);k,l=src.index(e+pad,s-pad)
   dep=-src.read(1,window=Window(j,i,l-j+1,k-i+1),masked=True).filled(np.nan).astype(float)
   xs=src.transform.c+(np.arange(j,l+1)+.5)*150;ys=src.transform.f-(np.arange(i,k+1)+.5)*150
   np.savez_compressed(fn,x=xs,y=ys,depth=dep.astype('f'))
 z=np.load(fn);xs,ys,dep=z['x'],z['y'],z['depth'].astype(float)
 lon=ll(xs,np.zeros_like(xs))[0];lat=ll(np.zeros_like(ys),ys)[1]
 mask=sh.contains_xy(obj,lon[None,:],lat[:,None])
 inA=sh.contains_xy(A,lon[None,:],lat[:,None]);inB=sh.contains_xy(B,lon[None,:],lat[:,None])
 dy,dx=np.gradient(dep);slope=np.degrees(np.arctan(np.hypot(dx,dy)/(150*np.cos(np.deg2rad(lat[:,None])))))
 good=mask&np.isfinite(dep);ok=mask&np.isfinite(slope)
 result=dict(site=name,lon=x,lat=y,area_km2=q.area,grid_centres=mask.sum(),valid_pct=100*good.sum()/mask.sum(),survey_pct=100*np.mean((inA|inB)[mask]),min_depth=np.nanmin(dep[mask]),median_depth=np.nanmedian(dep[mask]),max_depth=np.nanmax(dep[mask]),slope_median=np.nanmedian(slope[mask]),slope95=np.nanpercentile(slope[mask],95),steep15_pct=100*np.mean(slope[ok]>15),nearest_contact_km=D[0][0],contact=D[0][1])
 print(name,[(k,round(float(v),3) if not isinstance(v,str) else v) for k,v in result.items()])
 return result,(lon,lat,dep,slope,mask)
def circle(x,y,R):
 import pyproj
 az=np.arange(0,360,1,dtype=float)
 X,Y,_=pyproj.Geod(ellps='WGS84').fwd(np.full_like(az,x),np.full_like(az,y),az,np.full_like(az,R*1000))
 return sh.Polygon(np.c_[X,Y])
def areas():
 yield 'seam',p,5500
 yield 'ridge',circle(93.84,-34.52,5),2500
 for sel in ['base','turn','turnFuel','calm']:
  row=fit[fit.case==sel].iloc[0]
  yield sel,circle(row.lon,row.lat,10),2000
if __name__=='__main__':
 results=[local(*a)[0] for a in areas()]
 pd.DataFrame(results).to_csv('terrain.csv',index=False,float_format='%.5f')
