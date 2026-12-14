"""Public archive client for G. Herbert (2023), Mendeley Data V4, doi:10.17632/nr4vt4h8gt.4.
Cache data locally for noncommercial research. Use stored ZIP directory and CRC to check transfers.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import time,struct,requests,zlib,io,zipfile,sys,hashlib
HOME=Path(__file__).resolve().parent
CACHE=HOME/'.cache'
CACHE.mkdir(exist_ok=True)
URL='https://data.mendeley.com/public-api/zip/nr4vt4h8gt/download/4'
def part(pair):
    a,b=pair
    p=CACHE/f'part-{a}-{b}'
    if p.exists() and p.stat().st_size==b-a+1:return p
    for k in range(6):
        try:
            response=requests.get(URL,headers={'Range':f'bytes={a}-{b}'},timeout=130)
            assert response.status_code==206 and response.headers['Content-Range'].startswith(f'bytes {a}-{b}/')
            assert len(response.content)==b-a+1
            p.write_bytes(response.content)
            print('Data block',a,b,flush=True)
            return p
        except Exception as e:
            if k==5:raise
            print('retry',a,k,type(e).__name__,flush=True);time.sleep(k*4+2)
def directory():
    tail=CACHE/'mendeley.tail'
    if not tail.exists():
        r=requests.get(URL,headers={'Range':'bytes=-100000'},timeout=70)
        assert r.status_code==206 and len(r.content)==100000
        tail.write_bytes(r.content)
        (CACHE/'size.txt').write_text(r.headers['Content-Range'].split('/')[-1])
    z=zipfile.ZipFile(io.BytesIO(tail.read_bytes()))
    offset=int((CACHE/'size.txt').read_text())-tail.stat().st_size
    files=z.infolist()
    for f in files:
        f.header_offset+=offset
        assert f.compress_type==8
    return files
def split(a,b,size=4*1024*1024):
    return [(i,min(b,i+size-1)) for i in range(a,b+1,size)]
def get_entries(raw=False):
    entries=directory()
    blocks=[(0,entries[9].header_offset-1),(entries[12].header_offset,entries[13].header_offset-1)]
    if raw:blocks+=sum([split(entries[i].header_offset,entries[i+1].header_offset-1) for i in (10,9,11)],[])
    with ThreadPoolExecutor(3) as pool:
        for _ in pool.map(part,blocks):pass
    for i,f in enumerate(entries[:13]):
        if i in (9,10,11) and not raw:continue
        p=CACHE/Path(f.filename).name
        assert p.parent==CACHE
        if p.exists() and p.stat().st_size==f.file_size:continue
        h=f.header_offset
        spans=[pair for pair in blocks if pair[1]>=h and pair[0]<entries[i+1].header_offset]
        de=zlib.decompressobj(-15)
        crc=0
        with p.with_suffix('.partial').open('wb') as out:
            for j,pair in enumerate(spans):
                buf=part(pair).read_bytes()
                if j==0:
                    start=h-pair[0]
                    assert buf[start:start+4]==b'PK\x03\x04'
                    buf=buf[start+30+sum(struct.unpack_from('<HH',buf,start+26)):]
                data=de.decompress(buf)
                out.write(data)
                crc=zlib.crc32(data,crc)
            assert de.eof and crc==f.CRC and out.tell()==f.file_size
        p.with_suffix('.partial').replace(p)
        print(p.name,p.stat().st_size,flush=True)
def get_animation():
    entry=directory()[-1]
    assert entry.filename.endswith('Feb25_animation.mp4')
    dest=CACHE/'Feb25_animation.mp4'
    if dest.exists() and zlib.crc32(dest.read_bytes())==entry.CRC:return dest
    data=part((entry.header_offset,int((CACHE/'size.txt').read_text())-1)).read_bytes()
    assert data[:4]==b'PK\x03\x04'
    p=30+sum(struct.unpack_from('<HH',data,26))
    b=zlib.decompress(data[p:p+entry.compress_size],-15)
    assert len(b)==entry.file_size and zlib.crc32(b)==entry.CRC
    dest.write_bytes(b)
    return dest
if __name__=='__main__':
    get_entries('--raw' in sys.argv)
    if '--movie' in sys.argv:get_animation()
