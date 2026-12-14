from tiles import *
import time, json
from shapely.geometry import shape
from shapely import contains_xy
from scipy.ndimage import distance_transform_edt
import pandas as pd
path=Path('tiles');path.mkdir(exist_ok=True)
def gettile(t):
 z,c,r=t;name=f'L{z}R{r}C{c}.png';loc=path/name
 for i in range(3):
  try:
   if not loc.exists():
    a=requests.get(bases[0]+name,timeout=15);a.raise_for_status()
    Image.open(BytesIO(a.content)).verify();loc.write_bytes(a.content)
   return np.asarray(Image.open(loc).convert('RGBA'))
  except Exception as err: time.sleep(1)
 raise ValueError(name)
def mosaic(z,w,s,e,n):
 c,r=tile(w,n,z);d,q=tile(e,s,z)
 c,r,d,q=map(int,(c,r,d,q))
 mat=np.zeros(((q-r+1)*256,(d-c+1)*256,4),np.uint8)
 jobs=[(z,i,j) for i in range(c,d+1) for j in range(r,q+1)]
 with cf.ThreadPoolExecutor(6) as pool:
  for (_,i,j),v in zip(jobs,pool.map(gettile,jobs)):
   mat[(j-r)*256:(j-r+1)*256,(i-c)*256:(i-c+1)*256]=v
 lon=((np.arange(mat.shape[1])+.5)/256+c)/2**z*360-180
 lat=np.rad2deg(np.arctan(np.sinh(np.pi*(1-2*((np.arange(mat.shape[0])+.5)/256+r)/2**z))))
 return mat,lon,lat
def window(name,z,x,y,pad):
 a,lon,lat=mosaic(z,x-pad*1.25,y-pad,x+pad*1.25,y+pad)
 dx=(lon[1]-lon[0])*111.32*np.cos(np.radians(y))
 pos=(np.argmin(abs(lat-y)),np.argmin(abs(lon-x)))
 val=a[:,:,3]>128
 print(name,dx,'km/pixel',pos,'nearest visible km',distance_transform_edt(~val)[pos]*dx if val.any() else None,flush=True)
 Image.fromarray(a).save(name+'_sonar.png')
 return a,lon,lat
if __name__=='__main__':
 p=shape(json.load(open('check.geojson'))['features'][1]['geometry'])
 a,x,y=mosaic(12,92.33,-35.01,92.84,-34.64)
 mask=contains_xy(p,x[None,:],y[:,None]);ok=a[:,:,3]>128
 print('SEAM',mask.sum(),(mask&ok).sum(),distance_transform_edt(~ok)[mask].min()*(x[1]-x[0])*91.4,flush=True)
 Image.fromarray(a).save('seam_sonar.png')
 for name,lon,lat,pad in [('ridge',93.84,-34.52,.027),('FE0194',92.771017,-34.681567,.022),('control',88.986971,-37.891387,.009)]:
  window(name,14,lon,lat,pad)
