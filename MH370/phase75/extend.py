"""Same-span requests at +/-1.85 degrees to keep the GMRT grid level fixed. Preserve all common pixels."""
import sys
from pathlib import Path
P75=Path(__file__).resolve().parent;C75=P75/'.cache';C75.mkdir(exist_ok=True)
sys.path.insert(0,str(P75.parent/'phase74'))
from targets import *
from archive72 import fetch
from source72 import PROV,rio,cf,sha,tile
from replicate import composite
from urllib.parse import parse_qsl,urlsplit
def get(pair):
    n,side=pair
    u=PROV['bathymetry_tiles'][n]['url']
    args=dict(parse_qsl(urlsplit(u).query))
    assert u.startswith('https://www.gmrt.org/services/GridServer?west=')
    w,e=[float(args[k])+side*1.85 for k in ('west','east')]
    url='https://www.gmrt.org/services/GridServer?west=%.3f&east=%.3f&south=%s&north=%s&format=geotiff&resolution=med&layer=topo'%(w,e,args['south'],args['north'])
    path=C75/(n+f'_{side}.tif')
    b=fetch(url,path)
    with rio.open(path) as f:
        x,y,z=grid72(n)
        t=f.transform;dx=x[1]-x[0]
        a=f.read(1)
        # Native column pitch from first-to-last center span divided by N (not N-1).
        pitch=(x[-1]-x[0])/len(x)
        assert pitch==36/2**14
        i=round((t.c+t.a/2-x[0])/pitch)
        xx=t.c+(np.arange(f.width)+.5)*t.a;yy=t.f+(np.arange(f.height)+.5)*t.e
        out=dict(name=n,side=side,url=url,sha256=sha(b),dx=t.a,dy=t.e,n=f.width,m=f.height,start=i,ok=False)
        if len(yy)==len(y) and abs(t.a-dx)<1.e-8 and np.allclose(y,yy,atol=1.e-9,rtol=0):
            assert abs(xx[0]-x[0]-i*pitch)<1.e-9
            l=max(0,i);r=min(i+f.width,len(x))
            d=abs(z[:,l:r]-a[:,l-i:r-i])
            shift=xx[l-i:r-i]-x[l:r]
            out.update(shared=np.isfinite(d).sum(),mismatch=(d>0).sum(),maximum=np.nanmax(d),offset_m=abs(shift).max()*K*1.e3*np.cos(np.deg2rad(y.mean())),ok=not np.any(d>0))
    return out
def join(n):
    x,y,z=grid72(n)
    q=pd.read_csv(P75/'tiles75.csv')
    v=q[q.name==n].sort_values('side')
    assert v.ok.all()
    b,c=v.start.to_numpy()
    right=c+v.n.iloc[1]
    xs=x[0]+(np.arange(b,right))*(x[1]-x[0])
    out=np.full((len(y),len(xs)),np.nan,'f')
    for t in v.itertuples():
        with rio.open(C75/(n+f'_{t.side}.tif')) as f:out[:,t.start-b:t.start-b+f.width]=f.read(1)
    out[:,-b:len(x)-b]=z
    # Trim to useful columns with at least 0.03 deg of margin beyond computed support.
    s=pd.read_csv(P74/'support.csv').query('res==1000 & r_nm==40').set_index('band').loc[n]
    assert xs[0]<s.west_deg-.03 and xs[-1]>s.east_deg+.03
    keep=(xs>=min(s.west_deg-.04,x[0]))&(xs<=max(s.east_deg+.04,x[-1]))
    return xs[keep],y,out[:,keep],int((-b)-np.flatnonzero(keep)[0])
def run():
    with cf.ThreadPoolExecutor(3) as pool:
        v=pd.DataFrame(list(pool.map(get,[(n,s) for n in NAMES for s in (-1,1)])))
    print(v.drop(columns=['url','sha256']).to_string(index=False),flush=True)
    v.to_csv(P75/'tiles75.csv',index=False)
def display():
    keys=set()
    for n in NAMES:
        x,y,z,shift=join(n)
        i,j=px(x,y)
        keys.update((a,b) for a in np.unique(i//256) for b in np.unique(j//256))
    with cf.ThreadPoolExecutor(5) as pool:t=pd.DataFrame(list(pool.map(tile,sorted(keys))))
    t.to_csv(P75/'web75.csv',index=False)
    print(t.groupby(['status','mode']).size())
if __name__=='__main__':
    if 'map' not in sys.argv:run()
    if 'map' in sys.argv:display()
