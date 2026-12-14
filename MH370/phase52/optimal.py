"""GeoCAT 82625 archived bathymetry. Read public zip directory and requested tiles only."""
from pathlib import Path
from hashlib import sha256
import io,sys,requests,json,time,zipfile,pandas as pd
from concurrent.futures import ThreadPoolExecutor
HERE=Path(__file__).resolve().parent
CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
URL='https://files.ausseabed.gov.au/survey/MH370Search_Surveys_GeoCAT_82625_GeoTIFF.zip'
def metadata():
    filename=HERE/'source.json'
    if not filename.exists():
        with requests.get(URL,headers={'Range':'bytes=0-1023'},timeout=40,stream=True) as r:
            print(r.status_code,r.headers.get('Content-Range'),r.headers.get('Content-Length'),r.headers.get('etag'))
            if r.status_code!=206:print(next(r.iter_content(300)));r.raise_for_status()
            assert r.status_code==206 and r.content.startswith(b'PK')
            d=dict(url=URL,bytes=int(r.headers['Content-Range'].split('/')[-1]),etag=r.headers.get('ETag'),updated=r.headers.get('Last-Modified'))
            filename.write_text(json.dumps(d,indent=2)+'\n',encoding='utf8')
    return json.loads(filename.read_text(encoding='utf8'))
BLOCK=8388608
class Stream(io.RawIOBase):
    def __init__(self):
        self.d=metadata();self.n=self.d['bytes'];self.pos=0
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,i,whence=0):
        self.pos=i+(0 if whence==0 else self.pos if whence==1 else self.n)
        return self.pos
    def get(self,block):
        lo=block*BLOCK;hi=min(lo+BLOCK,self.n)-1
        name=CACHE/f'block_{block}'
        if name.exists() and name.stat().st_size==hi-lo+1:return name
        for j in range(5):
            try:
                with requests.get(URL,headers={'Range':f'bytes={lo}-{hi}'},stream=True,timeout=(25,100)) as r:
                    assert r.status_code==206 and r.headers['Content-Range']==f'bytes {lo}-{hi}/{self.n}'
                    assert r.headers['ETag']==self.d['etag']
                    v=r.content;assert len(v)==hi-lo+1
                    name.write_bytes(v)
                    print('read',block,len(v),flush=True)
                    return name
            except Exception as e:
                if j>=4:raise
                print(repr(e)[:100]);time.sleep(2+j)
    def read(self,n=-1):
        j=self.pos
        end=self.n if n<0 else min(self.n,j+n)
        if end<=j:return b''
        self.pos=end
        parts=[]
        for b in range(j//BLOCK,(end-1)//BLOCK+1):
            with self.get(b).open('rb') as f:
                i=max(0,j-b*BLOCK);f.seek(i)
                parts.append(f.read(min(BLOCK,end-b*BLOCK)-i))
        return b''.join(parts)
def catalog():
    a=Stream()
    with zipfile.ZipFile(a) as z:
        rows=[dict(name=i.filename,sz=i.file_size,compressed=i.compress_size,start=i.header_offset,crc=f'{i.CRC:08x}') for i in z.infolist()]
    v=pd.DataFrame(rows)
    v.to_csv(HERE/'index.csv',index=False)
    print(len(v),v.compressed.sum())
    print(v.head(8).to_string(index=False))
if __name__=='__main__':catalog()
