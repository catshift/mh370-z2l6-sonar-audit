import requests,concurrent.futures as cf,pathlib as pl,time,zipfile
url='https://files.ausseabed.gov.au/survey/Southern%20Indian%20Ocean%20(MH370)%20Bathymetry%202017%20150m.zip'
size=202911079
def fetch(var):
 u=f'https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/pressure/{var}.2014.nc.ascii?{var}[263:1:265][7:1:9][31:1:55][30:1:45]'
 r=requests.get(u,timeout=45);r.raise_for_status();assert '1877466' in r.text
 pl.Path(var+'.txt').write_bytes(r.content)
 print(var, len(r.content),flush=True)
def chunk(i):
 a=i*2**22;b=min(size,a+2**22)-1; p=pl.Path(f'bath{i}.part')
 if p.exists() and p.stat().st_size==b-a+1:return
 for j in range(4):
  try:
   t=time.time();r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=45); assert r.status_code==206 and len(r.content)==b-a+1
   p.write_bytes(r.content);print(i,round(time.time()-t,2),flush=True);return
  except Exception as e:print('retry',i,str(e)[:70],flush=True)
 raise ValueError(i)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as pool:
  list(pool.map(fetch,['uwnd','vwnd','air']))
  if not pl.Path('bath.zip').exists():
   n=range((size+2**22-1)//2**22)
   list(pool.map(chunk,n))
   with open('bath.zip','wb') as o:
    for i in n:o.write(pl.Path(f'bath{i}.part').read_bytes())
   with zipfile.ZipFile('bath.zip') as z:print(z.namelist()[:10]);assert z.testzip()==None
   for i in n:pl.Path(f'bath{i}.part').unlink()
