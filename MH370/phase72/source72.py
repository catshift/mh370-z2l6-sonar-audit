"""Pinned data URLs in the archived metadata. Retrieve independently, no execution of imported code."""
from archive72 import *
import numpy as np,rasterio as rio,concurrent.futures as cf
from PIL import Image
PROV=json.loads(entry(22,'data_provenance.json'))
NAMES=list(PROV['bathymetry_tiles'])
GA='https://mh370-tiles.ausseabed.gov.au/MH370_Phase2_5m_WGS84/'
def sha(b):return hashlib.sha256(b).hexdigest()
def grid72(name):
    with rio.open(C72/(name+'.tif')) as f:
        a=f.transform
        x=a.c+(np.arange(f.width)+.5)*a.a
        y=a.f+(np.arange(f.height)+.5)*a.e
        z=f.read(1)
        if f.nodata is not None:z[z==f.nodata]=np.nan
        return x,y,z
def px(x,y):
    return np.floor((x+180)*2**18/360).astype(int),np.floor((1-np.arcsinh(np.tan(np.deg2rad(y)))/np.pi)*2**17).astype(int)
def download(name):
    m=PROV['bathymetry_tiles'][name]
    url=m['url']
    assert url.startswith('https://www.gmrt.org/services/GridServer?west=')
    b=fetch(url,C72/(name+'.tif'))
    x,y,z=grid72(name)
    return dict(name=name,source=url,sha256=sha(b),match=sha(b)==m['sha256'],m=len(y),n=len(x),min=np.nanmin(z),max=np.nanmax(z))
def tile(key):
    i,j=key
    name=f'L10R{j}C{i}.png'
    p=C72/name
    status=404
    if not p.exists():
        for attempt in range(4):
            try:
                r=requests.get(GA+name,timeout=30)
                if r.status_code==404:p.write_bytes(b'');break
                r.raise_for_status()
                im=Image.open(io.BytesIO(r.content));im.load()
                assert im.size==(256,256)
                p.write_bytes(r.content)
                break
            except Exception:
                if attempt==3:raise
                time.sleep(attempt+1)
    b=p.read_bytes()
    if b:
        status=200;mode=Image.open(io.BytesIO(b)).mode
    else:mode=''
    return dict(tile=name,status=status,mode=mode,bytes=len(b),sha256=sha(b))
def run():
    with cf.ThreadPoolExecutor(3) as pool:
        v=pd.DataFrame(list(pool.map(download,NAMES)))
    print(v[['name','match','m','n']].to_string(index=False),flush=True)
    v.to_csv(P72/'gmrt.csv',index=False)
    keys=set()
    for n in NAMES:
        x,y,_=grid72(n);a,b=px(x,y)
        keys.update((i,j) for i in np.unique(a//256) for j in np.unique(b//256))
    with cf.ThreadPoolExecutor(6) as pool:
        t=pd.DataFrame(list(pool.map(tile,sorted(keys))))
    t.to_csv(P72/'tiles.csv',index=False)
    print(t.groupby(['status','mode']).size(),flush=True)
if __name__=='__main__':run()
