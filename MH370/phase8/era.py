"""A checked, small ERA5 clip using public Zarr byte ranges and Blosc independent blocks.
Data source and attribution in SOURCES.md. No keys required.
"""
import json,struct,hashlib,itertools,time,sys
from pathlib import Path
import requests,numcodecs,numpy as np,pandas as pd
from datetime import datetime,timedelta
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
STORE=CACHE/'era';STORE.mkdir(exist_ok=True)
BASE='https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3/'
UTC=datetime(2014,3,7,18)
HOUR=int((UTC-datetime(1900,1,1)).total_seconds()/3600)
YEARS=range(-1,8)
VARIABLES={'u':'u_component_of_wind','v':'v_component_of_wind','t':'temperature','z':'geopotential'}
PRES=[150,175,200,225,250,300,350,400,450,500,600,700,850,925,1000]
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,begin=None,end=None):
    for j in range(5):
        try:
            headers={'Accept-Encoding':'identity'}
            if begin is not None:headers['Range']=f'bytes={begin}-{end-1}'
            r=requests.get(url,headers=headers,timeout=(16,100))
            r.raise_for_status()
            if begin is not None:
                assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {begin}-{end-1}/')
                assert len(r.content)==end-begin
            return r.content
        except Exception as ex:
            if j==4:raise
            print('retry',url.split('/')[-1],begin,type(ex).__name__,flush=True);time.sleep(j+1)
def readmeta():
    f=CACHE/'era-meta.json'
    if not f.exists():f.write_bytes(get(BASE+'.zmetadata'))
    m=json.loads(f.read_bytes())['metadata']
    def vector(k,idx):
        z=m[k+'/.zarray']
        p=STORE/(k+str(idx)+'.bin')
        if not p.exists():p.write_bytes(get(BASE+k+'/'+str(idx)))
        b=p.read_bytes()
        data=b if z['compressor'] is None else numcodecs.get_codec(z['compressor']).decode(b)
        return np.frombuffer(data,z['dtype'])
    size=m['time/.zarray']['chunks'][0]
    h=vector('time',HOUR//size)
    assert np.array_equal(h[HOUR%size-1:HOUR%size+8],HOUR+np.array(list(YEARS)))
    assert m['time/.zattrs']['units'].startswith('hours since 1900-01-01')
    x,y,p=[vector(s,0) for s in ('longitude','latitude','level')]
    assert np.array_equal(x,np.arange(0,360,.25)) and np.array_equal(y,np.arange(90,-90.01,-.25))
    ix=np.where((x>=74)&(x<=116))[0]
    iy=np.where((y>=-47)&(y<=14))[0]
    ip=np.array([np.flatnonzero(p==v)[0] for v in PRES])
    return m,ix,iy,ip,x[ix],y[iy]
def decode(header,buf,starts,lenblock,first):
    n=len(starts)
    h=header[:4]+struct.pack('<III',n*lenblock,lenblock,16+4*n+len(buf))
    table=(starts.astype(np.int64)-first+16+4*n).astype('<u4').tobytes()
    a=numcodecs.blosc.decompress(h+table+buf)
    assert len(a)==n*lenblock
    return np.frombuffer(a,'<f4')
def subset(t,short,meta,verify=False):
    m,ix,iy,ip,x,y=meta
    key=VARIABLES[short];url=BASE+key+'/'+str(HOUR+t)+'.0.0.0'
    z=m[key+'/.zarray']
    assert z['dtype']=='<f4' and z['order']=='C' and z['chunks']==[1,37,721,1440]
    assert m[key+'/.zattrs']['_ARRAY_DIMENSIONS']==['time','level','latitude','longitude']
    h=get(url,0,4096)
    ver,comp,flags,byte,size,block,csize=struct.unpack('<4B3I',h[:16])
    assert ver==2 and byte==4 and not flags&2 and size==37*721*1440*4
    n=(size+block-1)//block
    starts=np.frombuffer(h,'<u4',count=n,offset=16)
    sorted_=np.sort(starts)
    assert sorted_[0]==16+n*4 and np.unique(starts).size==n and sorted_[-1]<csize
    limits=np.r_[sorted_[1:],csize]
    rank=starts.argsort().argsort()
    ans=np.empty((len(ip),len(iy),len(ix)),dtype='<f4')
    count=4096;requests_=1
    for j,p in enumerate(ip):
        points=(p*721+iy[:,None])*1440+ix[None,:]
        b0=points.min()*4//block;b1=points.max()*4//block+1
        assert b1<n
        l=int(starts[b0:b1].min());r=int(limits[rank[b0:b1]].max())
        if r-l>6500000: # Blocks sometimes occur out of order in parallel Blosc encoders.
            chunks=[];positions=[];cur=0
            for k in range(b0,b1):
                v=get(url,int(starts[k]),int(limits[rank[k]]))
                chunks.append(v);positions.append(cur);cur+=len(v);requests_+=1
            buf=b''.join(chunks)
            data=decode(h,buf,np.array(positions),block,0)
        else:
            buf=get(url,l,r);requests_+=1
            data=decode(h,buf,starts[b0:b1],block,l)
        count+=len(buf)
        ans[j]=data[points-b0*(block//4)]
    assert np.isfinite(ans).all()
    if verify:
        # Only one full time/variable is needed to check the range decoder bit for bit.
        chunks=[]
        for a in range(0,csize,4194304):
            chunks.append(get(url,a,min(csize,a+4194304)))
        raw=b''.join(chunks)
        ref=np.frombuffer(numcodecs.get_codec(z['compressor']).decode(raw),z['dtype']).reshape(z['chunks'])[0]
        assert np.array_equal(ref[np.ix_(ip,iy,ix)],ans)
        (ROOT/'era_decode_check.json').write_text(json.dumps(dict(url=url,sha256=sha(raw),values=ans.size,exact=True),indent=2))
        print('full chunk match',sha(raw),flush=True)
    return ans,dict(key=short,rel_hour=t,utc=(UTC+timedelta(hours=t)).isoformat(),source=url,bytes_read=count,
                    calls=requests_,source_size=csize,sha256_le_float32=sha(ans.tobytes()),vmin=float(ans.min()),vmax=float(ans.max()))
def main(probe=False):
    meta=readmeta()
    def one(args):
        t,k=args
        p=STORE/f'{k}_{t}.npz'
        verify=(t==0 and k=='u' and not (ROOT/'era_decode_check.json').exists())
        if not p.exists() or verify:
            tm=time.time();a,q=subset(t,k,meta,verify)
            np.savez_compressed(p.with_suffix('.next.npz'),a=a,d=json.dumps(q))
            p.with_suffix('.next.npz').replace(p)
            print(t,k,q['bytes_read'],round(time.time()-tm,1),flush=True)
        z=np.load(p);d=json.loads(str(z['d']))
        assert d['sha256_le_float32']==sha(z['a'].tobytes())
        return z['a'],d
    if probe:return one((-1,'u'))
    jobs=[(t,k) for k in VARIABLES for t in YEARS]
    with ThreadPoolExecutor(4) as pool:out=list(pool.map(one,jobs))
    d=pd.DataFrame([v for _,v in out]);d.to_csv(ROOT/'era_sources.csv',index=False)
    z={k:np.stack([v for v,r in out if r['key']==k]) for k in VARIABLES}
    assert (ROOT/'era_decode_check.json').is_file()
    np.savez_compressed(CACHE/'era8.npz',x=meta[4],y=meta[5],p=PRES,hours=list(YEARS),**z)
    print(d.groupby('key')[['calls','bytes_read']].sum().to_string(),flush=True)
if __name__=='__main__':main('probe' in sys.argv)
