"""Check the v3 and v4 ZIP directory metadata and hash the files extracted in herbert.py."""
import hashlib,zlib,zipfile,requests,csv
from herbert import URL,CACHE,HOME,directory
def snapshot():
    old=CACHE/'m3.tail'
    if not old.exists():
        r=requests.get(URL[:-1]+'3',headers={'Range':'bytes=-100000'},timeout=90)
        assert r.status_code==206 and len(r.content)==100000
        old.write_bytes(r.content)
    v3={u.filename.split('/')[-1]:u for u in zipfile.ZipFile(old).infolist()}
    fields=['name','size4','crc4','size3','crc3','local_sha256']
    rows=[]
    for q in directory():
        name=q.filename.split('/')[-1]
        p=CACHE/name
        digest=''
        if p.is_file():
            h=hashlib.sha256();c=0
            with p.open('rb') as file:
                for b in iter(lambda:file.read(2**20),b''):
                    c=zlib.crc32(b,c);h.update(b)
            assert p.stat().st_size==q.file_size and c==q.CRC
            digest=h.hexdigest()
        v=v3.get(name)
        if name.endswith('.csv'):
            assert (q.file_size,q.CRC)==(v.file_size,v.CRC)
        rows.append([name,q.file_size,'%08x'%q.CRC,v.file_size if v else '',('%08x'%v.CRC) if v else '',digest])
    with (HOME/'archive_versions.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(fields);w.writerows(rows)
if __name__=='__main__':snapshot()
