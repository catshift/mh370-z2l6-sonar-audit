"""Expand the NOAA GDP test set through 2016. Cache new public chunks; reuse the phase 3 downloads."""
from pathlib import Path
import json,requests,time,concurrent.futures as cf
import numpy as np,pandas as pd,numcodecs
HOME=Path(__file__).resolve().parent
OLD=HOME.parent/'phase3'
BASE='https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/experimental/gdp6h_ragged_sep23.zarr/'
C=HOME/'.cache'/'gdp'
C.mkdir(exist_ok=True,parents=True)
meta=json.loads((OLD/'gdp.json').read_text(encoding='utf8'))['metadata']
EPOCH=1394236800
FINAL=int(np.datetime64('2016-11-01T00:00:00','s').astype('int64'))
def get(job):
    k,n=job
    p=C/f'{k}.{n}'
    other=OLD/'raw'/p.name
    if other.exists():p=other
    attrs=meta[k+'/.zarray']
    for r in range(5):
        try:
            if p.exists():b=p.read_bytes()
            else:
                a=requests.get(BASE+k+'/'+str(n),timeout=95)
                a.raise_for_status();b=a.content
            out=np.frombuffer(numcodecs.get_codec(attrs['compressor']).decode(b),dtype=attrs['dtype'])
            assert len(out)==attrs['chunks'][0]
            if not p.exists():p.write_bytes(b)
            return out
        except Exception as e:
            print('retry',job,type(e).__name__,flush=True)
            if r==4:raise
            time.sleep(2*r+1)
def fetch():
    with cf.ThreadPoolExecutor(3) as pool:
        sizes,ids,start,end,drog,stop=pool.map(get,[(k,0) for k in ('rowsize','id','start_date','end_date','drogue_lost_date','typedeath')])
        cuts=np.r_[0,np.cumsum(sizes)]
        chunk=meta['time/.zarray']['chunks'][0]
        step=meta['drogue_status/.zarray']['chunks'][0]
        intersects=np.flatnonzero((end>=EPOCH)&(start<=FINAL))
        blocks=sorted(set(n for i in intersects for n in range(cuts[i]//chunk,(cuts[i+1]-1)//chunk+1)))
        status=sorted(set(n for i in intersects for n in range(cuts[i]//step,(cuts[i+1]-1)//step+1)))
        print(len(intersects),len(blocks),len(status),flush=True)
        present=dict(zip(status,pool.map(get,[('drogue_status',u) for u in status])))
        def subset(n):
            t,x,y=[get((v,n)) for v in ('time','lon','lat')]
            i=np.flatnonzero((t>=EPOCH)&(t<FINAL)&(x>=28)&(x<=121)&(y>=-51)&(y<=-2))
            if not len(i):return np.empty((0,8))
            j=i+n*chunk
            q=np.searchsorted(cuts,j,side='right')-1
            d=np.full(len(i),-1,dtype=int)
            for key in np.unique(j//step):
                flag=(j//step)==key
                d[flag]=present[key][j[flag]%step]
            assert set(d).issubset({0,1})
            return np.c_[ids[q],t[i],x[i],y[i],drog[q],d,end[q],stop[q]]
        samples=[]
        for i,a in enumerate(pool.map(subset,blocks)):
            samples.append(a)
            if i%10==0:print('rows complete through',i,flush=True)
    obs=np.concatenate(samples)
    assert (np.diff(obs[:,1])[np.diff(obs[:,0])==0]>0).all()
    before=np.load(OLD/'buoys.npz')['obs']
    _,t,x,y,loss,status,end,cause=obs.T
    shared=(t<=np.datetime64('2015-08-01','s').astype('int64'))&(x>=35)&(x<=120)&(y>=-50)&(y<=-5)
    assert np.array_equal(before,obs[shared,:5])
    print(obs.shape,len(np.unique(obs[:,0])),before.shape,flush=True)
    print(pd.crosstab(status,np.sign(t-loss)),flush=True)
    final=np.r_[obs[:-1,0]!=obs[1:,0],True]
    print('final matches',pd.crosstab(cause[final],(end==t)[final]),flush=True)
    np.savez_compressed(HOME/'drifters.npz',obs=obs)
if __name__=='__main__':fetch()
