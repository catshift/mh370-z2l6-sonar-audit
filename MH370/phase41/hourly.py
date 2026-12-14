"""NOAA hourly product v2.01.1 metadata, to independently check categorical labels."""
from archive import *
import json
base='https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/latest/gdp-v2.01.1.zarr/'
meta=json.loads((CACHE/'v2011.body').read_bytes())['metadata']
def gethourly(job,net=False):
    k,i=job
    a=meta[k+'/.zarray']
    path=CACHE/('hour_'+k+'.'+str(i))
    if not path.exists():
        assert net,job
        for attempt in range(5):
            try:
                r=d.requests.get(base+k+'/'+str(i),timeout=(25,100))
                r.raise_for_status();data=r.content
                path.write_bytes(data)
                break
            except d.requests.RequestException as exc:
                if attempt==4:raise
                print('retry',k,i,type(exc).__name__,flush=True)
                d.time.sleep(1+attempt*2)
    raw=path.read_bytes()
    v=np.frombuffer(d.numcodecs.get_codec(a['compressor']).decode(raw),dtype=a['dtype'])
    assert len(v)==a['chunks'][0]
    return v[:a['shape'][0]-i*a['chunks'][0]],len(raw),hashlib.sha256(raw).hexdigest()
def readhourly(k):return gethourly((k,0))[0]
def fetchall(queue,tag):
    def download(job):
        v,n,h=gethourly(job,True)
        return dict(field=job[0],index=job[1],size=n,nrows=len(v),sha256=h)
    with cf.ThreadPoolExecutor(4) as work:
        a=pd.DataFrame(work.map(download,queue))
    a.to_csv(HERE/(tag+'_hourly.csv'),index=False)
if __name__=='__main__':
    fetchall([(k,0) for k in ['id','location_type','rowsize','start_date','end_date','deploy_date','expno','DrogueCenterDepth','WMO']],'meta')
    print(np.unique(readhourly('location_type'),return_counts=True))
