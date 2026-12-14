from fetch import *
from calendar import monthrange
def subset(var,y,m):
 s=f'{y}_{m:02d}'
 url=f'https://thredds.nci.org.au/thredds/dodsC/gb6/BRAN/BRAN2020/daily/ocean_{var}_{s}.nc.dods?{var}[0:3:{monthrange(y,m)[1]-1}][0:1:0][290:5:640][449:5:1119]'
 return url
def tiny(task):
 var,y,m=task;path=Path(f'{var}{y}{m:02d}.subset')
 if path.exists():return
 for j in range(2):
  try:
   a=time.time()
   r=requests.get(subset(var,y,m),timeout=90,stream=True);r.raise_for_status()
   print('header',path,round(time.time()-a,1),r.headers.get('Content-Length'),flush=True)
   b=r.content;assert b.startswith(b'Dataset') and len(b)>350000
   path.write_bytes(b);print(path,len(b),round(time.time()-a,1),flush=True);return
  except Exception as ex:print('err',path,str(ex)[:120],flush=True)
if __name__=='__main__':tiny(('u',2014,3))
