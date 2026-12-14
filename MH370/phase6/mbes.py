"""Separate Phase 1 MBES backscatter product as a rough geological covariate only."""
import download as d
from download import HOME,CACHE
import zipfile,json
import hashlib
import rasterio as rio
URL='https://files.ausseabed.gov.au/survey/MH370-MultibeamEchoSounder-MBES-SearchPhase-1-BackscatterGrids-30m-2017.zip'
SIZE=583119653
ETAG='"9c7cde38e15a8e4a6aa680f262abff15-112"'
def main():
    root=CACHE/'phase1'
    root.mkdir(exist_ok=True)
    if (root/'mbes.tif').exists() and (HOME/'mbes.json').exists():
        with (root/'mbes.tif').open('rb') as f:
            actual=hashlib.file_digest(f,'sha256').hexdigest()
        if actual==json.loads((HOME/'mbes.json').read_text())[0]['sha256']:
            print('Verified existing MBES product')
            return
    old=d.CACHE,d.URL,d.SIZE,d.ETAG
    d.CACHE,d.URL,d.SIZE,d.ETAG=root,URL,SIZE,ETAG
    try:
        with d.ThreadPoolExecutor(2) as pool:
            for _ in pool.map(d.fetch,range((SIZE+d.CHUNK-1)//d.CHUNK)):pass
        products=[]
        with zipfile.ZipFile(d.Parts()) as z:
            for item in z.infolist():
                print(item.filename,item.file_size)
                if not item.filename.lower().endswith('.tif'):continue
                assert len(products)==0
                path=root/'mbes.tif'
                with path.with_suffix('.part').open('wb') as dest:digest=d.transfer(z,item,dest)
                path.with_suffix('.part').replace(path)
                products.append(dict(url=URL,etag=ETAG,product=item.filename,size=item.file_size,sha256=digest))
                with rio.open(path) as f:print(f.profile,f.nodata,f.bounds)
        (HOME/'mbes.json').write_text(json.dumps(products,indent=2))
    finally:d.CACHE,d.URL,d.SIZE,d.ETAG=old
if __name__=='__main__':main()
