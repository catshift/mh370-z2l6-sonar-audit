"""Public tile check, not an independent survey. Compare to the common 5 m masks."""
from voids import *
import requests,concurrent.futures as cf
from PIL import Image
from io import BytesIO
sys.path.append(str(HOME.parent/'phase3'))
from tiles import tile,bases
store=CACHE/'maptiles'
store.mkdir(exist_ok=True)
def pull(k):
    z,c,r=k
    name=f'L{z}R{r}C{c}.png'
    path=store/name
    for folder in (HOME.parent/'phase3'/'tiles',HOME.parent/'phase2'/'tiles',store):
        old=folder/name
        if old.is_file():
            f=Image.open(old).convert('RGBA')
            assert f.size==(256,256)
            return np.asarray(f)[:,:,3].copy()
    for i in range(4):
        try:
            res=requests.get(bases[0]+name,timeout=22);res.raise_for_status()
            f=Image.open(BytesIO(res.content)).convert('RGBA')
            assert f.size==(256,256)
            path.write_bytes(res.content)
            return np.asarray(f)[:,:,3].copy()
        except (ValueError,OSError,requests.exceptions.RequestException):
            if i==3:raise
            time.sleep(i+1)
def bounds(p,z):
    # Measure a local area with at least 0.5 km of adjacent data past the fitted radius.
    r=min(p.rad_m+580,1650)
    mx,my=scales(p.y)
    c,t=tile(p.x-r/mx,p.y+r/my,z)
    d,b=tile(p.x+r/mx,p.y-r/my,z)
    return [(z,i,j) for i in range(int(c),int(d)+1) for j in range(int(t),int(b)+1)]
def report(z=14):
    candidates=table().query('rad_m>=95')
    tasks=[(p,bounds(p,z)) for p in candidates.itertuples()]
    need=list(dict.fromkeys(k for p,keys in tasks for k in keys))
    print('need',len(need),flush=True)
    with cf.ThreadPoolExecutor(3) as pool:
        a=dict(zip(need,pool.map(pull,need)))
    out=[]
    with ExitStack() as stack:
        r=mask_sources(stack)
        for p,keys in tasks:
            c,t=keys[0][1:]
            w=keys[-1][1]-c+1;h=keys[-1][2]-t+1
            alpha=np.empty((h*256,w*256),'u1')
            for k in keys:
                i=k[1]-c;j=k[2]-t
                alpha[j*256:(j+1)*256,i*256:(i+1)*256]=a[k]
            lon=((np.arange(alpha.shape[1])+.5)/256+c)/2**z*360-180
            lat=np.rad2deg(np.arctan(np.sinh(np.pi*(1-2*((np.arange(alpha.shape[0])+.5)/256+t)/2**z))))
            direct=np.maximum.reduce([readxy(v,lon,lat) for v in r.values()])>0
            tile_on=alpha>=128
            mx,my=scales(p.y)
            dist=np.hypot((lon-p.x)[None,:]*mx,(lat-p.y)[:,None]*my)
            test=dist<=p.rad_m+500
            core=dist<=p.rad_m-15
            mismatch=((direct!=tile_on)&test).sum()
            out.append(dict(id=p.id,x=p.x,y=p.y,radius=p.rad_m,web_min=dist[tile_on].min() if tile_on.any() else np.nan,
                web_min_alpha1=dist[alpha>0].min() if alpha.any() else np.nan,
                direct_min=dist[direct].min() if direct.any() else np.nan,n=test.sum(),mismatch=mismatch,
                frac=mismatch/test.sum(),web_core=tile_on[core].mean(),web_local=tile_on[test].mean(),direct_local=direct[test].mean()))
    q=pd.DataFrame(out)
    q.to_csv(HOME/f'webcheck{z}.csv',index=False,float_format='%.7f')
    print(q.drop(columns=['x','y','n','mismatch']).round(3).head(12).to_string(index=False))
    print(q[['frac','web_core','web_local']].describe())
if __name__=='__main__':report()
