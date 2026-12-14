from pathlib import Path
import json,numpy as np,numcodecs,requests,time,concurrent.futures as cf,os
os.chdir(Path(__file__).resolve().parent)
B='https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/experimental/gdp6h_ragged_sep23.zarr/'
meta=json.load(open('gdp.json'))['metadata']
Path('raw').mkdir(exist_ok=True)
def get(q):
 var,n=q;f=Path(f'raw/{var}.{n}'); m=meta[var+'/.zarray']
 for i in range(5):
  try:
   if not f.exists():
    a=requests.get(B+var+'/'+str(n),timeout=30);a.raise_for_status();f.write_bytes(a.content)
   return np.frombuffer(numcodecs.get_codec(m['compressor']).decode(f.read_bytes()),dtype=m['dtype'])
  except Exception as e:
   if i==4:raise
   time.sleep(i+1)
def epoch(s):return int(np.datetime64(s,'s').astype(int))
if __name__=='__main__':
 with cf.ThreadPoolExecutor(6) as pool:
  r,id0,start,end,drog=pool.map(get,[(v,0) for v in ['rowsize','id','start_date','end_date','drogue_lost_date']])
  off=np.r_[0,np.cumsum(r)]; print('rows',off[-1],flush=True)
  beg=epoch('2014-03-08');stop=epoch('2015-08-01')
  pick=np.where((end>=beg)&(start<=stop))[0];chunk=181780
  blocks=sorted(set(n for i in pick for n in range(off[i]//chunk,(off[i+1]-1)//chunk+1)))
  print(len(pick),len(blocks),flush=True)
  out=[]
  def block(n):
   t=get(('time',n));y=get(('lat',n));x=get(('lon',n));sel=(t>=beg)&(t<=stop)&(x>=35)&(x<=120)&(y>=-50)&(y<=-5)
   if not sel.any():return np.empty((0,5))
   ii=np.searchsorted(off,np.where(sel)[0]+n*chunk,side='right')-1
   return np.c_[id0[ii],t[sel],x[sel],y[sel],drog[ii]]
  for j,dat in enumerate(pool.map(block,blocks)):
   out.append(dat)
   if j%10==0:print('chunk',j,flush=True)
  a=np.concatenate(out); np.savez_compressed('buoys.npz',obs=a)
  print(a.shape,len(np.unique(a[:,0])),a[:3])
