"""Inspect actual arrays before treating a published resolution label as an elevation field."""
from optimal import *
import rasterio as rio
import numpy as np
def readtiles():
    s=Stream()
    with zipfile.ZipFile(s) as z:
        files=[t for t in z.namelist() if t.startswith('SJ45/') and not t.endswith('/') or t.endswith(('.htm','.txt'))]
        results=[]
        for k in files:
            v=z.read(k)
            r=dict(file=k,size=len(v),sha256=sha256(v).hexdigest())
            if k.endswith('.tif'):
                p=CACHE/Path(k).name
                p.write_bytes(v)
                with rio.open(p) as f:
                    r.update(width=f.width,height=f.height,channels=f.count,crs=f.crs,
                             x=f.transform.c,y=f.transform.f,resx=f.transform.a,resy=f.transform.e,
                             colors=','.join(t.name for t in f.colorinterp),dtype=f.dtypes[0])
                    print(r,flush=True)
            else:
                (CACHE/Path(k).name).write_bytes(v)
                if k.endswith('.txt'):print(v)
            results.append(r)
        pd.DataFrame(results).to_csv(HERE/'tiles.csv',index=False)
if __name__=='__main__':readtiles()
