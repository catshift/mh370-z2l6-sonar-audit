"""Read-only data retrieval, public CC BY-NC 4.0 GFW dataset. Complete MD5 before use."""
from catalog import *
import requests,hashlib,time,zipfile
from concurrent.futures import ThreadPoolExecutor
C=a.CACHE
def inventory():
    r=a.js('fishing')
    assert r['metadata']['license']['id']=='cc-by-nc-4.0' and r['metadata']['doi']=='10.5281/zenodo.14982712'
    return {v['key']:v for v in r['files']}
def files(k):
    if k=='docs':return ['README-fleet-v3.txt','README-known-issues-v3.txt','fleet-daily-v3.schema.json','README-mmsi-v3.txt','mmsi-daily-v3.schema.json']
    if k.startswith('m'):return [f'mmsi-daily-csvs-10-v3-{k[1:]}.zip']
    return [f'fleet-daily-csvs-100-v3-{int(k)}.zip']
def verify(f,file):
    if not file.is_file() or file.stat().st_size!=f['size']:return False
    with file.open('rb') as h:return f['checksum']=='md5:'+hashlib.file_digest(h,'md5').hexdigest()
def one(key):
    f=inventory()[key]
    url=f['links']['self']
    p=C/key;tmp=C/(key+'.part')
    assert url=='https://zenodo.org/api/records/14982712/files/'+key+'/content'
    if verify(f,p):return p
    for attempt in range(5):
        start=tmp.stat().st_size if tmp.exists() else 0
        try:
            if start==f['size'] and verify(f,tmp):tmp.replace(p);return p
            if start>=f['size']:start=0
            u=url if attempt%2==0 else f'https://zenodo.org/records/14982712/files/{key}?download=1'
            with requests.get(u,stream=True,headers={'Range':'bytes=%d-'%start} if start else {},timeout=(35,200)) as r:
                if r.status_code in [403,429]:
                    print(key,r.status_code,'limited',r.headers.get('Retry-After'),flush=True);return None
                r.raise_for_status()
                if r.status_code==206:assert r.headers['Content-Range'].startswith(f'bytes {start}-')
                else:start=0
                print(key,r.status_code,'from',start,r.headers.get('Content-Length'),flush=True)
                with tmp.open('ab' if start else 'wb') as h:
                    for k,v in enumerate(r.iter_content(262144)):
                        h.write(v)
                        if k%256==255:print(key,h.tell(),flush=True)
            if verify(f,tmp):
                tmp.replace(p)
                print(key,'verified',f['checksum'],flush=True);return p
            print(key,'length/checksum mismatch',tmp.stat().st_size,flush=True)
        except Exception as ex:print('retry',key,type(ex).__name__,str(ex)[:120],flush=True)
        if attempt<4:time.sleep(6*(attempt+1))
    return None
def load(k):
    key=files(str(k))[0]
    f=inventory()[key]
    p=C/key
    assert verify(f,p),key
    return zipfile.ZipFile(p)
if __name__=='__main__':
    queue=[s for k in sys.argv[1:] for s in files(k)]
    with ThreadPoolExecutor(2) as work:
        result=list(work.map(one,queue))
        assert all(result)
