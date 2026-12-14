"""Retrieve NOAA OISST over the late drift domain, and preserve the native 0.01 C precision."""
from pathlib import Path
import datetime as dt, struct, time, requests
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.ndimage import distance_transform_edt, map_coordinates
HOME=Path(__file__).resolve().parent
CACHE=HOME/'.cache'
URL='https://psl.noaa.gov/thredds/dodsC/Datasets/noaa.oisst.v2.highres/sst.day.mean.{}.nc.dods?sst[{}:1:{}][175:1:316][178:1:448]'
D0=dt.date(2014,3,8)
def parse(b):
    b=b.split(b'Data:\n')[1]
    o=0
    def read(dtype):
        nonlocal o
        n,m=struct.unpack_from('>ii',b,o)
        assert n==m
        o+=8
        a=np.frombuffer(b,dtype=dtype,offset=o,count=n).astype(float)
        o+=n*np.dtype(dtype).itemsize
        return a
    data=read('>f4')
    t=read('>f8')-(D0-dt.date(1800,1,1)).days
    y,x=read('>f4'),read('>f4')
    assert o==len(b) and data.size==len(t)*len(y)*len(x)
    return t,y,x,data.reshape(len(t),len(y),len(x))
def fetch(task):
    year,i,j=task
    p=CACHE/f'sst-{year}-{i:03d}.bin'
    for k in range(5):
        try:
            if p.exists(): return parse(p.read_bytes())
            response=requests.get(URL.format(year,i,j),timeout=140)
            response.raise_for_status()
            out=parse(response.content)
            assert out[0].size==j-i+1
            p.write_bytes(response.content)
            print('NOAA',year,i,j,len(response.content),flush=True)
            return out
        except Exception as e:
            print('retry',year,i,e,flush=True)
            if k==4: raise
            time.sleep(k*4+1)
def retrieve():
    CACHE.mkdir(exist_ok=True)
    tasks=[(year,i,min(end,i+11)) for year,start,end in [(2014,334,364),(2015,0,209)] for i in range(start,end+1,12)]
    with ThreadPoolExecutor(3) as pool:parts=list(pool.map(fetch,tasks))
    t=np.concatenate([r[0] for r in parts])
    y,x=parts[0][1:3]
    data=np.concatenate([r[3] for r in parts])
    assert (t==np.arange(268,509)).all()
    assert all(np.array_equal(y,r[1]) and np.array_equal(x,r[2]) for r in parts)
    land=data[0]<-1e6
    assert ((data<-1e6)==land).all()
    assert (data[:,~land]>-3).all() and (data[:,~land]<40).all()
    assert np.isclose(data[-1,275-175,223-178],24.4,atol=.001)
    data[:,land]=-100
    print(t[[0,-1]],y[[0,-1]],x[[0,-1]],data.shape)
    np.savez_compressed(HOME/'oisst.npz',t=t,y=y,x=x,cdeg=np.rint(data*100).astype(np.int16))
class SST:
    def __init__(self,path=HOME/'oisst.npz'):
        a=np.load(path)
        self.t,self.y,self.x=[a[i] for i in ('t','y','x')]
        sst=a['cdeg'].astype('f')/100
        self.land=land=sst[0]<-80
        ix=distance_transform_edt(land,return_distances=False,return_indices=True)
        sst[:,land]=sst[:,ix[0][land],ix[1][land]]
        self.sst=sst
    def __call__(self,t,y,x):
        return map_coordinates(self.sst,np.broadcast_arrays(t-self.t[0],(y-self.y[0])*4,(x-self.x[0])*4),order=1,mode='constant',cval=np.nan)
if __name__=='__main__':retrieve()
