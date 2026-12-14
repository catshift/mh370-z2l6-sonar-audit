from scan import *
from pyproj import Transformer
from scipy.ndimage import label,map_coordinates
from scipy.spatial import cKDTree
from rasterio.features import shapes
from affine import Affine
import shapely as sh
from shapely.ops import transform
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
xy=Transformer.from_crs(4326,3857,always_xy=True).transform
ll=Transformer.from_crs(3857,4326,always_xy=True).transform
def getarea(name,x,y,z):
 a,lon,lat=mosaic(z,x-.06,y-.05,x+.06,y+.05)
 X=xy(lon,np.zeros_like(lon))[0];Y=xy(np.zeros_like(lat),lat)[1]
 k=np.cos(np.deg2rad(y));pix=(X[1]-X[0]);dx=pix*k
 u,v=xy(x,y);radius=np.hypot((X-u)[None,:],(Y-v)[:,None])*k
 mask=radius<5000
 assert not any([mask[:,0].any(),mask[:,-1].any(),mask[0].any(),mask[-1].any()])
 blank=(a[:,:,3]==0)&mask
 m,num=label(blank)
 ns=np.bincount(m.ravel())[1:]
 peak=np.argmax(ns)+1 if num else -1
 largest=(m==peak)
 Z=np.load(name+'.npz');depth=Z['depth'];dy,dp=np.gradient(depth)
 slope=np.degrees(np.arctan(np.hypot(dp,dy)/(150*k)))
 i=np.round((Z['y'][0]-Y)/150).astype(int)
 j=np.round((X-Z['x'][0])/150).astype(int)
 angles=slope[np.clip(i,0,len(depth)-1)[:,None],np.clip(j,0,depth.shape[1]-1)[None,:]]
 valid=np.isfinite(angles)&mask
 assert valid.sum()>.95*mask.sum()
 info=dict(site=name,z=z,px_m=dx,blank_km2=blank.sum()*dx**2/1e6,largest_km2=largest.sum()*dx**2/1e6,pct_slope15_in_blank=np.mean(angles[blank&valid]>15)*100 if blank.any() else 0,pct_slope15_in_circle=np.mean(angles[valid]>15)*100,diameter_m=distance_transform_edt(largest).max()*2*dx if num else 0)
 print({k:round(float(v),3) if not isinstance(v,str) else v for k,v in info.items()},flush=True)
 features=[]
 if z==14 and num:
  T=Affine(pix,0,X[0]-pix/2,0,-pix,Y[0]+pix/2)
  for p,val in shapes(largest.astype('uint8'),mask=largest,transform=T):
   obj=transform(ll,sh.make_valid(shape(p)))
   print('bounds',obj.bounds,flush=True)
   features.append(dict(type='Feature',geometry=sh.geometry.mapping(obj),properties={'label':'largest transparent region in GA map only, not an identified object','site':name,'km2':info['largest_km2'],'source':'Geoscience Australia, MH370 Phase 2, CC BY 4.0'}))
 return info,features,(a,blank,largest,angles,(X-u)*k/1000,(Y-v)*k/1000)
if __name__=='__main__':
 f=pd.read_csv('profiles.csv').groupby('case').head(1)
 rows=[]; feats=[]
 for name,x,y in [('ridge',93.84,-34.52),*f[f.case.isin(['turnFuel','turn','base'])][['case','lon','lat']].values]:
  for z in [14,13,12]:
   info,s,data=getarea(name,x,y,z);rows.append(info);feats+=s
 pd.DataFrame(rows).to_csv('sonar_check.csv',index=False,float_format='%.6f')
 Path('display_gaps.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=feats)))
