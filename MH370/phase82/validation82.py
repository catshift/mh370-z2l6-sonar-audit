"""Native rectangle check at single-sensor constant cores and zoom-14 display controls."""
from pathlib import Path
import sys
P82=Path(__file__).resolve().parent;C82=P82/'.cache';C82.mkdir(exist_ok=True)
sys.path[:0]=[str(P82.parent/k) for k in ('phase81','phase3')]
from pairs81 import *
import runpy
tiler=runpy.run_path(str(ROOT/'phase3'/'tiles.py'))
tile,bases=tiler['tile'],tiler['bases']
from hashlib import sha256
from PIL import Image
from io import BytesIO
import time
def path82(i,j):
    file=f'L14R{j}C{i}.png'
    for folder in [C82,ROOT/'phase6'/'.cache'/'maptiles',ROOT/'phase3'/'tiles',ROOT/'phase2'/'tiles']:
        if (folder/file).exists():return folder/file
    return C82/file
def get_image(i,j):
    return np.asarray(Image.open(path82(i,j)).convert('RGBA'))
def pull82(key):
    i,j=key;p=path82(i,j)
    url=bases[0]+p.name
    if not p.is_file():
        for k in range(4):
            try:
                r=requests.get(url,timeout=30);r.raise_for_status()
                assert Image.open(BytesIO(r.content)).size==(256,256)
                p.write_bytes(r.content)
                break
            except Exception:
                if k==3:raise
                time.sleep(k+1)
    return dict(url=url,sha256=sha256(p.read_bytes()).hexdigest())
from concurrent.futures import ThreadPoolExecutor
import requests
def exact(key,t,f):
    a=f.transform
    mx,my=ga.scales(t.y)
    i0,j0=(~a)*(t.x,t.y)
    l=int(i0)-160;j=int(j0)-160
    u=l+np.arange(321);v=j+np.arange(321)
    data=ga.readij(f,u,v)
    x=a.c+(u+.5)*a.a;y=a.f+(v+.5)*a.e
    dx=np.maximum(abs((x-t.x)*mx)-mx*a.a/2,0.)
    dy=np.maximum(abs((y-t.y)*my)+my*a.e/2,0.)
    rr=np.hypot(dy[:,None],dx[None,:])
    bad=data!=t.value if key==t.sensor else ga.usable(data)
    if key==t.sensor:assert data[160,160]==t.value
    return rr[bad].min(initial=600.),int(bad[rr<=100].sum())
def main():
    v=pd.read_csv(ROOT/'phase80'/'plates.csv.gz')
    q=v[(v.series=='single')&(v.rad>=50)].copy()
    keys=set()
    for t in q.itertuples():
        mx,my=ga.scales(t.y)
        h=min(t.rad+40.,240.)
        c,r=tile(t.x-h/mx,t.y+h/my,14);e,b=tile(t.x+h/mx,t.y-h/my,14)
        for i in range(int(c),int(e)+1):
            for j in range(int(r),int(b)+1):keys.add((i,j))
    with ThreadPoolExecutor(4) as pool:
        src=pd.DataFrame(list(pool.map(pull82,sorted(keys))))
    src.to_csv(P82/'tiles.csv',index=False)
    images={(i,j):get_image(i,j) for i,j in keys}
    rows=[]
    with ga.ExitStack() as stack:
        fs=ga.opens(stack)
        for t in q.itertuples():
            row=dict(id=t.id,layer=t.sensor,x=t.x,y=t.y,value=t.value,masked_radius=t.rad)
            for k,f in fs.items():
                rad,num=exact(k,t,f)
                row[k+'_radius']=rad;row[k+'_fail100']=num
            row['exact']=min(row[k+'_radius'] for k in fs)
            c,r=tile(t.x,t.y,14)
            x0=round(float(c)*256-.5);y0=round(float(r)*256-.5)
            i=x0+np.arange(-35,36);j=y0+np.arange(-35,36)
            x=(i+.5)*360/2**22-180;y=np.rad2deg(np.arctan(np.sinh(np.pi*(1-(j+.5)/2**21))))
            mx,my=ga.scales(t.y)
            d=np.hypot((x[None,:]-t.x)*mx,(y[:,None]-t.y)*my)
            m=d<max(25.,min(t.rad-15,row['exact']-15))
            a=np.array([images[(int(u//256),int(v//256))][v%256,u%256] for u,v in zip(*[w[m] for w in np.meshgrid(i,j)])])
            row.update(web_n=len(a),web_alpha=(a[:,3]>=128).mean(),web_values=len(np.unique(a[:,:3],axis=0)),
                web_std=a[:,:3].std(axis=0).max(),web_range=float(np.ptp(a[:,:3],axis=0).max()),web_mean=a[:,:3].mean())
            rows.append(row)
    c=pd.DataFrame(rows)
    c.to_csv(P82/'check.csv',index=False,float_format='%.8f')
    print('sites',len(c),'tiles',len(keys),'exact100',sum(c.exact>=100))
    print(c.nlargest(13,'exact')[['id','x','y','value','masked_radius','exact','web_n','web_alpha','web_values','web_range']].round(4).to_string(index=False))
if __name__=='__main__':main()
