"""Test for a resolvable B31 feature at the two predicted projections. Display-only calculations."""
from pathlib import Path
import json,sys,io
P48=Path(__file__).resolve().parent;D48=P48/'.cache'
sys.path.insert(0,str(P48.parent/'phase46'))
from crossings import *
from PIL import Image
import xml.etree.ElementTree as ET
from pyproj import Geod
from scipy.optimize import brentq
from scipy.spatial import cKDTree
G=Geod(ellps='WGS84')
def projected():
    u=pd.read_csv(HERE46/'moving.csv')
    q=pd.read_csv(P48.parent/'phase30'/'pair_paths.csv.gz')
    w=u.query("sensor=='AQUA' and seconds<5000")
    for r in w.itertuples():
        pt=q[q.scenario==r.scenario]
        h=np.interp(r.seconds,pt.seconds,pt.km)
        t=pd.Timestamp(r.utc)
        z=fixed(nearest(27424,t),t,0)[0]
        pos=np.array(G2C.transform(r.x,r.y,h*1000))/1000
        def root(k):return G2C.transform(*((pos+k*(pos-z))*1000),direction='INVERSE')
        x,y,h0=root(brentq(lambda k:root(k)[2],0,.15));assert abs(h0)<.0001
        yield dict(site=r.scenario,utc=r.utc,height=h,ax=r.x,ay=r.y,x=x,y=y,delta=G.inv(x,y,r.x,r.y)[2]/1.e3)
    yield dict(site='fixed',utc='',height=0,ax=94.12879,ay=5.36613,x=94.12879,y=5.36613,delta=0.)
def palette():
    tab=[]
    for t in ET.fromstring((D48/'color.body').read_bytes()).iter('ColorMapEntry'):
        if t.get('transparent')=='true':continue
        colour=list(map(int,t.get('rgb').split(',')))
        low,high=map(float,t.get('value')[1:-1].split(','))
        tab.append(colour+[low,high])
    t=np.array(tab);return cKDTree(t[:,:3]),t[:,3:]
def frame(day,row):
    k='gibstest' if day==7 and row==18 else f'B31_{day}_{row}_60'
    z=np.array(Image.open(D48/(k+'.body')).convert('RGBA'))
    assert z.shape==(512,512,4)
    tree,t=palette()
    d,j=tree.query(z[:,:,:3])
    valid=(z[:,:,3]==255)&(d==0)
    temp=np.where(valid,t[j].mean(2),np.nan)
    x=90.+(np.arange(512)+.5)*4.5/512
    y=90.-(np.arange(512)+.5+row*512)*4.5/512
    return x,y,temp,t[j],valid
def run():
    rows=[]
    for p in projected():
        for day in [6,7,8]:
            x,y,temp,rangeT,valid=frame(day,18 if p['site']=='fixed' else 19)
            X,Y=np.meshgrid(x,y)
            d=G.inv(X,Y,X*0+p['x'],Y*0+p['y'])[2]/1000.
            j,i=np.unravel_index(d.argmin(),d.shape)
            bg=temp[(d>=5)&(d<20)&valid]
            for rad in [1,3,5,10,20]:
                m=d<=rad
                t=temp[m&valid]
                q=dict(**p,day=day,r=rad,n=m.sum(),ok=valid[m].sum(),near=d[j,i],value=temp[j,i],
                    low=rangeT[j,i,0] if valid[j,i] else np.nan,high=rangeT[j,i,1] if valid[j,i] else np.nan,
                    bg=np.median(bg) if len(bg) else np.nan,noise=np.median(abs(bg-np.median(bg)))/.67449 if len(bg) else np.nan,
                    p95=np.percentile(bg,95) if len(bg) else np.nan,min=t.min() if len(t) else np.nan,
                    max=t.max() if len(t) else np.nan,median=np.median(t) if len(t) else np.nan,
                    warm=np.mean(bg>=temp[j,i]) if len(bg) and valid[j,i] else np.nan,
                    cold=np.mean(bg<=temp[j,i]) if len(bg) and valid[j,i] else np.nan)
                rows.append(q)
    f=pd.DataFrame(rows)
    print(f.query('r==3').round(3).to_string(index=False))
    f.to_csv(P48/'projected.csv',index=False,float_format='%.8f')
    # Ideal one-square-kilometre footprint, blackbody mixing, no attenuation, central 11 micron approximation.
    table=[]
    C=1.438776877e-2/11.e-6
    def flux(k):return 1./np.expm1(C/k)
    for b in (285.,295.,300.):
        for obj in [200.,220.,250.,330.,400.,600.,900.]:
            step=.6 if obj>b else -.6
            for size in (1.,10.,100.,1000.):
                u=flux(b)+(flux(obj)-flux(b))*size/1e6
                table.append(dict(base=b,T=obj,m2=size,change=C/np.log1p(1/u)-b,
                          required_m2=(flux(b+step)-flux(b))*1e6/(flux(obj)-flux(b))))
    v=pd.DataFrame(table);v.to_csv(P48/'contrast.csv',index=False,float_format='%.9f')
    print(v.query('base==295 and m2==1000').round(4).to_string(index=False))
if __name__=='__main__':run()
