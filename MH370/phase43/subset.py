"""Partial years: read only date members needed for independent controls, check directory CRC-32 and sizes."""
from index import *
import pandas as pd, numpy as np,io,struct,zlib
from functools import lru_cache
BASE=pd.Timestamp('2014-03-07')
def observations():
    x=pd.read_csv(HERE.parent/'phase22'/'bright.csv.gz')
    z=pd.read_csv(HERE.parent/'phase26'/'spots.csv.gz')
    ref=pd.read_csv(HERE.parent/'phase18'/'positives.csv').query('inner==3').iloc[-1]
    y=z[z.raw&z.clean&(z.excess>=ref.excess)&(z.snr>=ref.snr)&(z.distance<=22)]
    result=[]
    for q,source in [(x,'wide'),(y,'strip')]:
        w=q[['delta','x','y','peak','excess','snr','good','km']].copy()
        w['source']=source;w['day']=BASE+pd.to_timedelta(w.delta,unit='D')
        result.append(w)
    v=pd.concat(result,ignore_index=True)
    assert not set(x.delta)&set(y.delta)
    return v
def days(yr):
    d=observations()
    a=BASE.replace(year=yr)
    extras=[a+pd.Timedelta(days=j) for j in [-1,0,1]]
    return sorted(set(d.loc[d.day.dt.year==yr,'day'])|set(extras))
@lru_cache()
def offsets(yr):
    p=C/f'footer{yr}'
    if not p.exists():test(str(yr))
    n=inventory()[files(str(yr))[0]]['size']
    data=p.read_bytes()
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        idx=z.infolist()
        assert min(t.header_offset for t in idx)==65536-n
        return {v.filename:(v,v.header_offset+n-65536) for v in idx}
def key(day):
    return f'fleet-daily-csvs-100-v3-{day:%Y-%m-%d}.csv'
def check(info,data):
    body=zlib.decompress(data,-15)
    assert len(body)==info.file_size and zlib.crc32(body)==info.CRC
    return body
def retrieve(day):
    year=day.year
    info,start=offsets(year)[key(day)]
    assert info.compress_type==8 and info.flag_bits==0
    # Inspect the fixed local header and check the exact requested file name as well as metadata.
    path=C/(key(day)+'.deflate')
    url=inventory()[files(str(year))[0]]['links']['self']
    stop=start+30+len(key(day))+info.compress_size-1
    if not path.exists():
        for trial in range(4):
            try:
                with requests.get(url,headers={'Range':f'bytes={start}-{stop}'},stream=True,timeout=(28,120)) as r:
                    if r.status_code in [403,429]:
                        print('limited',day,r.status_code,r.headers.get('Retry-After'),flush=True);break
                    assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {start}-{stop}/')
                    q=r.content
                n,h=struct.unpack('<HH',q[26:30])
                assert q[:4]==b'PK\x03\x04' and q[30:30+n].decode()==key(day) and h==0
                raw=q[30+n:]
                assert len(raw)==info.compress_size
                check(info,raw)
                path.write_bytes(raw)
                break
            except Exception as ex:
                print(day,type(ex).__name__,str(ex)[:100],flush=True)
                if trial<3:time.sleep((1+trial)*7)
    raw=path.read_bytes()
    body=check(info,raw)
    return dict(date=day,member=info.filename,offset=start,size=len(raw),crc32=f'{info.CRC:08x}',sha256=hashlib.sha256(body).hexdigest())
def fetch(yr):
    work=days(yr)
    print(yr,len(work),'dates',flush=True)
    out=[]
    for i,x in enumerate(work):
        out.append(retrieve(x))
        if not i%5:print(i,x,flush=True)
    pd.DataFrame(out).to_csv(HERE/f'members_{yr}.csv',index=False)
if __name__=='__main__':
    for yr in sys.argv[1:]:fetch(int(yr))
