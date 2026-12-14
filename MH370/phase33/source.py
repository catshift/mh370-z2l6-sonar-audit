"""Static inspection of two open deposits. Never execute or unpack any code."""
import hashlib,sys,tarfile,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase32'))
import archives as a
def peers():
    for ident,checksum,ext in [('25164899','283b94f928e9356eb566bfe7fbefd1a7','.tar.gz'),('25164909','e224dc1a26cccf2a7ed872bfce4ac15e','.zip')]:
        r=a.js('peer_'+ident)
        f=r['files'][0];url=f['links']['self']
        assert r['metadata']['license']['id']=='cc-by-4.0'
        assert url.startswith('https://zenodo.org/api/records/'+ident+'/files/') and f['key'].endswith(ext)
        assert f['checksum']=='md5:'+checksum
        yield 'deposit_'+ident,url,checksum,ext
def contents():
    for k,url,ck,ext in peers():
        src=a.CACHE/(k+'.body')
        assert hashlib.md5(src.read_bytes()).hexdigest()==ck
        if ext=='.zip':
            with zipfile.ZipFile(src) as z:
                assert sum(i.file_size for i in z.infolist())<20_000_000
                for i in z.infolist():
                    if not i.is_dir():yield k,i.filename,z.read(i)
        else:
            with tarfile.open(src) as t:
                assert sum(i.size for i in t.getmembers())<20_000_000
                for i in t.getmembers():
                    if i.isfile():yield k,i.name,t.extractfile(i).read()
def entries(ident='899'):
    return {path.split('/',1)[-1]:v for k,path,v in contents() if k.endswith(ident)}
if __name__=='__main__':
    if 'fetch' in sys.argv:
        a.harvest({k:u for k,u,*_ in peers()},'deposits',sys.argv[2:])
    data=[]
    for key,name,buf in contents():
        data.append(dict(key=key,name=name,size=len(buf),sha256=hashlib.sha256(buf).hexdigest()))
    a.pd.DataFrame(data).to_csv(HERE/'files.csv',index=False)
