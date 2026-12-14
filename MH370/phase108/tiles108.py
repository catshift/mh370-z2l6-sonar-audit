"""Cross-check the scene, not time or target identity, on NASA GIBS display tiles."""
from pathlib import Path
from functools import lru_cache
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent
D=P/'.cache'
@lru_cache(None)
def palette(k):
    r={}
    for a in ET.parse(D/f'key_{k}.body').iter('ColorMapEntry'):
        if a.get('transparent')!='false':continue
        lo,hi=map(float,a.get('value')[1:-1].split(','))
        t=tuple(map(int,a.get('rgb').split(',')))
        if t in r:lo=min(lo,r[t][0]);hi=max(hi,r[t][1])
        r[t]=(lo,hi)
    return r
@lru_cache(18)
def tile(k,day,iy,ix):
    im=Image.open(D/f'{k}_{day}_{iy}_{ix}.body')
    assert im.size==(512,512)
    if k=='dnb':
        z=np.asarray(im.convert('RGBA')).astype(int)
        # Display intensity only, not DNB radiance.
        return np.where(z[:,:,3]>0,z[:,:,:3].mean(axis=2),np.nan)
    assert im.mode=='P'
    p=np.asarray(im); rgb=np.array(im.getpalette()).reshape(-1,3)
    val=np.full(256,np.nan)
    for i,c in enumerate(rgb):
        q=palette(k).get(tuple(c))
        if q and np.isfinite(q).all():val[i]=np.mean(q)
    return np.where(np.asarray(im.convert('RGBA'))[:,:,3]>0,val[p],np.nan)
def get(k,day,lon,lat):
    t=1.125 if k=='i5' else 4.5
    y=np.floor((90-lat)/t*512).astype(int);x=np.floor((lon+180)/t*512).astype(int)
    code=y//512*1000+x//512
    v=np.full(x.shape,np.nan)
    for j in np.unique(code):
        mask=code==j
        z=tile(k,day,j//1000,j%1000)
        v[mask]=z[y[mask]%512,x[mask]%512]
    return v
def main():
    q=pd.read_csv(P/'control.csv.gz')
    t=pd.read_csv(P/'lights.csv').query('target')
    lon=t.lon.item();lat=t.lat.item()
    # Keep identical centres off tile boundaries across dates for each layer.
    ref=[];dots=[]
    for k in ('i5','sst','dnb'):
        v=q if k=='i5' else q[q.lon<94.5]
        for day in (6,7,8):
            r=get(k,day,v.lon.values,v.lat.values)
            valid=np.isfinite(r)
            a=np.where(valid,v.centre,np.nan)
            ref.append(dict(layer=k,day=day,n=len(v),ok=valid.sum(),rho=spearmanr(r[valid],a[valid]).statistic,
                correlation=np.corrcoef(r[valid],a[valid])[0,1],
                valid_m15=np.median(v.centre[valid]),missing_m15=np.median(v.centre[~valid]) if not valid.all() else np.nan))
            tsize=1.125 if k=='i5' else 4.5
            sz=tsize/512
            yy,xx=np.mgrid[-18:19,-18:19] if k=='i5' else np.mgrid[-5:6,-5:6]
            xx=(np.floor((180+lon)/sz)+xx+.5)*sz-180
            yy=90-(np.floor((90-lat)/sz)+yy+.5)*sz
            km=np.hypot((xx-lon)*110.85,(yy-lat)*110.58)
            z=get(k,day,xx,yy)
            centre=z.ravel()[km.argmin()]
            near=z[km<=1]
            bg=z[(km>=2)&(km<=4)]
            ok=np.isfinite(near)
            dots.append(dict(layer=k,day=day,centre=centre,n=near.size,valid=ok.sum(),lo=np.nanmin(near) if ok.any() else np.nan,
                hi=np.nanmax(near) if ok.any() else np.nan,med_bg=np.nanmedian(bg),q05_bg=np.nanquantile(bg,.05),q95_bg=np.nanquantile(bg,.95)))
    for name,d in [('pairing',ref),('brackets',dots)]:
        a=pd.DataFrame(d)
        a.to_csv(P/f'{name}.csv',index=False,float_format='%.10g')
        print(a.round(4).to_string(index=False))
if __name__=='__main__':main()
