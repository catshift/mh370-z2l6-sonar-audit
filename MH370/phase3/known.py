from scan import *
import os
os.chdir(Path(__file__).resolve().parent)
def targets():
 yield 'IOS-001',89+23/60+5/3600,-37-40/60-18/3600
 yield 'IOS-002',88+59/60+14/3600,-37-53/60-28/3600
 for item in json.load(open('ga_contacts.geojson'))['features']:
  yield item['properties']['CONTACT_RE'],*item['geometry']['coordinates']
def square(x,y,z=14):
 return mosaic(z,x-.009,y-.007,x+.009,y+.007)
if __name__=='__main__':
 jobs=set()
 for name,x,y in targets():
  c,r=tile(x-.009,y+.007,14);d,q=tile(x+.009,y-.007,14)
  jobs.update((14,i,j) for i in range(int(c),int(d)+1) for j in range(int(r),int(q)+1))
 print('tiles to check',len(jobs),flush=True)
 with cf.ThreadPoolExecutor(5) as pool:
  for i,k in enumerate(pool.map(gettile,sorted(jobs))):
   if i%30==0:print(i,flush=True)
