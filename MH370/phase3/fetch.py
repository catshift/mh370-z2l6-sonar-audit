import requests,pathlib,concurrent.futures as cf,time,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
def current(v,y,m):
 return f'https://thredds.nci.org.au/thredds/ncss/grid/gb6/BRAN/BRAN2020/daily/ocean_{v}_{y}_{m:02d}.nc?var={v}&north=-4&south=-50&west=35&east=120&horizStride=4&vertCoord=2.5&temporal=all&accept=netcdf4'
def wind(v,y):
 return f'https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/surface_gauss/{v}wnd.10m.gauss.{y}.nc'
def fetch(pair):
 url,f=pair
 if Path(f).is_file():return
 for k in range(3):
  try:
   r=requests.get(url,timeout=80); r.raise_for_status()
   print(f,r.status_code,len(r.content),r.content[:40],flush=True)
   if f.endswith('.nc'):assert r.content[:3] in [b'\x89HD',b'CDF']
   Path(f).write_bytes(r.content);return
  except Exception as e:print('retry',f,str(e)[:125],flush=True);time.sleep(1+k)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(fetch,[(current('u',2014,3),'u201403.nc'),(wind('u',2014)+'.dds','wind.info'),(wind('u',2014)+'.ascii?lat,lon,time[264:1:268]','wind.grid')]))
