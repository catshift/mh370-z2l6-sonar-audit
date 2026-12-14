"""World Bank/IMF CC BY 4.0 shipping grid. Download to cache, read only GeoTIFF data."""
from pathlib import Path
import requests,hashlib,zipfile,sys,time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
D=Path(__file__).resolve().parent
CACHE=D/'.cache'
CACHE.mkdir(exist_ok=True)
ROOT='https://datacatalogfiles.worldbank.org/ddh-published/0037580/5/'
FILES=dict(all='DR0045406/shipdensity_global.zip',commercial='DR0045405/shipdensity_commercial_.zip',
    fish='DR0045403/ShipDensity_Fishing.zip',types='DR0045407/readme_ddh.txt',notes='DR0084213/readme.txt')
def probe(k):
    with requests.get(ROOT+FILES[k],headers={'Range':'bytes=0-1023'},stream=True,timeout=(15,45)) as r:
        print(k,r.status_code,r.headers.get('Content-Range'),r.headers.get('Content-Length'),
              r.headers.get('Content-Type'),next(r.iter_content(60))[:60],flush=True)
def obtain(k):
    url=ROOT+FILES[k]
    f=CACHE/FILES[k].split('/')[-1]
    if not f.exists():
        with requests.get(url,headers={'Range':'bytes=0-1023','Accept-Encoding':'identity'},stream=True,timeout=(15,70)) as r:
            r.raise_for_status()
            ranged=r.status_code==206
            n=int(r.headers['Content-Range'].split('/')[-1]) if ranged else int(r.headers.get('Content-Length',0))
            assert n<750_000_000
            if k in ('types','notes'):
                p=requests.get(url,timeout=40)
                p.raise_for_status()
                assert len(p.content)<4096
                f.write_bytes(p.content)
                print(k,p.text[:160],flush=True)
                return f
            assert next(r.iter_content(2))==b'PK'
        tmp=f.with_suffix('.part')
        chunk=8<<20
        def get(i):
            end=min(i+chunk,n)-1
            for attempt in range(5):
                try:
                    with requests.get(url,headers={'Range':f'bytes={i}-{end}','Accept-Encoding':'identity'},stream=True,timeout=(15,110)) as a:
                        a.raise_for_status()
                        assert a.status_code==206 and a.headers['Content-Range']==f'bytes {i}-{end}/{n}'
                        b=a.content
                        assert len(b)==end-i+1
                        return b
                except Exception:
                    if attempt==4:raise
                    time.sleep(2**attempt)
        if ranged:
            with ThreadPoolExecutor(3) as pool,tmp.open('wb') as file:
                for i,b in enumerate(pool.map(get,range(0,n,chunk))):
                    file.write(b)
                    if i%10==0:print(k,file.tell(),n,flush=True)
        else:
            with requests.get(url,stream=True,timeout=(15,120)) as r,tmp.open('wb') as file:
                r.raise_for_status()
                for b in r.iter_content(1<<20):
                    file.write(b)
                    assert file.tell()<750_000_000
        if n:assert tmp.stat().st_size==n
        assert zipfile.is_zipfile(tmp)
        tmp.replace(f)
    return f
def crop(k,f):
    with zipfile.ZipFile(f) as archive:
        keep=[a for a in archive.infolist() if a.filename.lower().endswith('.tif') and not a.is_dir()]
        assert len(keep)==1 and keep[0].file_size<12_000_000_000
        z=keep[0]
        print(k,z.filename,z.file_size,z.CRC,flush=True)
        src=CACHE/f'{k}.tif'
        if z.file_size>1_500_000_000:
            src='/vsizip/'+f.as_posix()+'/'+z.filename
        elif not src.exists() or src.stat().st_size!=z.file_size:
            with archive.open(z) as inp,src.with_suffix('.tmp').open('wb') as out:
                while b:=inp.read(8<<20):out.write(b)
            src.with_suffix('.tmp').replace(src)
        with rasterio.open(src) as ds:
            print(ds.width,ds.height,ds.crs,ds.transform,ds.dtypes,ds.nodata,flush=True)
            assert ds.count==1 and abs(ds.transform.a-.005)<1.e-6 and abs(ds.transform.e+.005)<1.e-6
            i,j=ds.index(89.5,10.0)
            u,v=ds.index(99.,1.)
            win=Window(j,i,v-j,u-i)
            a=ds.read(1,window=win)
            tr=ds.window_transform(win)
            x=tr.c+tr.a*(.5+np.arange(a.shape[1]))
            y=tr.f+tr.e*(.5+np.arange(a.shape[0]))
            np.savez_compressed(D/(k+'.npz'),a=a,x=x,y=y)
            return dict(entry=z.filename,crc=z.CRC,size=z.file_size,rows=a.shape[0],cols=a.shape[1],dtype=str(a.dtype),
                grid_sha256=hashlib.sha256(a.tobytes()).hexdigest(),nodata=ds.nodata)
def run(keys):
    out=[]
    for k in keys:
        f=obtain(k)
        with f.open('rb') as a:digest=hashlib.file_digest(a,'sha256').hexdigest()
        r=dict(layer=k,url=ROOT+FILES[k],bytes=f.stat().st_size,sha256=digest)
        if f.suffix=='.zip':r.update(crop(k,f))
        out.append(r)
    if set(keys)==set(FILES):pd.DataFrame(out).to_csv(D/'sources.csv',index=False)
if __name__=='__main__':
    if 'probe' in sys.argv:
        with ThreadPoolExecutor(3) as pool:list(pool.map(probe,FILES))
    else:run(sys.argv[1:] or ['types','notes','commercial','fish','all'])
