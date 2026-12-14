"""Range-check and extract the four public 5 m products by instrument. No online credentials needed."""
from pathlib import Path
import zipfile,requests,tempfile,hashlib,time,os,io,json,sys,zlib
from concurrent.futures import ThreadPoolExecutor
HOME=Path(__file__).resolve().parent
CACHE=HOME/'.cache'
CACHE.mkdir(exist_ok=True)
URL='https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip'
SIZE=5741836074
ETAG='"1cca5764c5f86917f88596b2097eddf5-1096"'
CHUNK=8388608
TAGS={0:'AUV',1:'Tow',2:'DHJ',3:'Go'}
def fetch(j):
    lo=j*CHUNK;hi=min(SIZE,lo+CHUNK)-1
    p=CACHE/f'{lo}_{hi}.bin'
    if p.exists() and p.stat().st_size==hi-lo+1:return p
    for k in range(7):
        try:
            t=time.time()
            with requests.get(URL,headers={'Range':f'bytes={lo}-{hi}'},timeout=(25,140),stream=True) as r:
                assert r.status_code==206 and r.headers['Content-Range']==f'bytes {lo}-{hi}/{SIZE}'
                assert r.headers['etag']==ETAG
                data=r.content
            assert len(data)==hi-lo+1
            tmp=p.with_suffix('.tmp')
            tmp.write_bytes(data);tmp.replace(p)
            print('chunk',j,len(data),round(time.time()-t,2),flush=True)
            return p
        except Exception as e:
            print('retry',j,k,str(e)[:120],flush=True)
            if k==6:raise
            time.sleep(2+k*4)
class Parts(io.RawIOBase):
    def __init__(self):self.at=0
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.at
    def seek(self,n,whence=0):
        self.at=n+(self.at if whence==1 else SIZE if whence==2 else 0)
        assert 0<=self.at<=SIZE
        return self.at
    def read(self,n=-1):
        end=SIZE if n<0 else min(self.at+n,SIZE)
        data=[]
        while self.at<end:
            j,d=divmod(self.at,CHUNK)
            count=min(CHUNK-d,end-self.at)
            with fetch(j).open('rb') as f:
                f.seek(d)
                buf=f.read(count)
            assert len(buf)==count
            self.at+=count;data.append(buf)
        return b''.join(data)
def transfer(z,f,dest):
    h=hashlib.sha256()
    n=0;c=0
    with z.open(f) as src:
        while buf:=src.read(CHUNK):
            n+=len(buf)
            c=zlib.crc32(buf,c)
            h.update(buf)
            dest.write(buf)
    assert n==f.file_size and c==f.CRC
    return h.hexdigest()
def extract(i,workers=4):
    key=TAGS[i]
    record=CACHE/f'{key}-extract.json'
    if record.exists():
        meta=json.loads(record.read_text())
        if all((CACHE/k['local']).is_file() and (CACHE/k['local']).stat().st_size==k['size'] for k in meta):return meta
    with zipfile.ZipFile(Parts()) as z:
        files=z.infolist()
        assert len(files)==4
        f=files[i]
        hi=(files[i+1].header_offset-1 if i<3 else SIZE-1)//CHUNK
        todo=list(range(f.header_offset//CHUNK,hi+1))
        print(key,f.filename,len(todo),'blocks',flush=True)
        with ThreadPoolExecutor(workers) as pool:
            for _ in pool.map(fetch,todo):pass
        with tempfile.TemporaryFile(dir=CACHE) as tmp:
            outer=transfer(z,f,tmp)
            tmp.seek(0)
            entries=[]
            with zipfile.ZipFile(tmp) as sub:
                for item in sub.infolist():
                    if item.is_dir():continue
                    name=item.filename
                    ext=Path(name).suffix.lower()
                    if ext not in ('.txt','.tif','.tiff'):
                        print('skipped',name);continue
                    to=CACHE/(key+ext)
                    assert not any(t['local']==to.name for t in entries)
                    with to.with_suffix('.part').open('wb') as output:
                        digest=transfer(sub,item,output)
                    to.with_suffix('.part').replace(to)
                    entries.append(dict(key=key,local=to.name,name=name,size=item.file_size,sha256=digest,
                                        crc32='%08x'%item.CRC,archive=f.filename,inner_zip_sha256=outer))
                    print('OK',key,to.name,item.file_size,digest,flush=True)
            assert any(k['local']==key+'.tif' for k in entries)
            record.write_text(json.dumps(entries,indent=2))
            return entries
def main(workers):
    rows=[]
    for i in (0,2,3,1):rows+=extract(i,workers)
    (HOME/'hashes.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 4)
