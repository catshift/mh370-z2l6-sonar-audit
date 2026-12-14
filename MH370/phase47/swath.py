"""Query only the required full-resolution regions from the NASA/NOAA source COGs."""
from meta import *
sys.path.insert(0,str(HERE.parent/'phase21'))
sys.path.insert(0,str(HERE.parent/'phase18'/'.cache'/'pkg'))
import revisit as rv
import numpy as np
from collections import namedtuple
from affine import Affine
BBOX={'pos2':(81.,11.5,84.5,14.8),'pos6':(109.5,16.2,113.,19.5),'light':(91.,2.,97.5,8.5),'arc':(85.,-41.,103.,-20.)}
Task=namedtuple('Task','id layer key n site')
def entries():
    for z in pd.read_csv(HERE/'granules.csv').itertuples():
        if not z.key.endswith('vis.co.json'):continue
        k=ar.CACHE/z.key
        assert hashlib.sha256(k.read_bytes()).hexdigest()==z.sha256
        q=json.loads(k.read_text())
        t=pd.Timestamp(q['properties']['datetime'])
        a,b,c,d=q['bbox']
        for lab,box in BBOX.items():
            if lab=='pos2' and t.day!=2 or lab=='pos6' and t.day!=6 or lab=='light' and t.day!=7:continue
            if lab=='arc' and not (t.day==7 and t.hour>=18 or t.day==8):continue
            x,y,u,v=box
            if a>u or c<x:continue
            yield lab,z.key.replace('.vis.co.json','')
def tasks(mode):
    prev=None
    if mode=='data':prev=pd.read_csv(HERE/'screen.csv')
    for lab,stem in entries():
        name=lab+'_'+stem.split('/')[-1].split('.')[0]
        if mode=='data' and prev[prev.id==name].nvalid.item()==0:continue
        layers=['vis'] if mode=='check' else ['samples','flag','tir']
        for layer in layers:
            key=stem+'.'+layer+'.co.tif'
            n=pd.read_csv(HERE/'granules.csv').query('key==@key')['size'].item()
            yield Task(name,layer,key,int(n),lab)
def read(name,layer='vis'):
    with np.load(ar.CACHE/(name+'_'+layer+'.npz')) as f:
        v=f['a'];assert hashlib.sha256(v.tobytes()).hexdigest()==str(f['digest'])
        tr=Affine(*f['trans'])
    x=tr.c+(np.arange(v.shape[1])+.5)*tr.a
    y=tr.f+(np.arange(v.shape[0])+.5)*tr.e
    return v,x,y
def one(z):
    r=rv.remote(z,BBOX[z.site],ar.CACHE,scale=120)
    v,x,y=read(z.id,z.layer)
    if z.layer=='vis':
        ok=v<=63
        r.update(nvalid=ok.sum(),frac=ok.mean(),dnmax=v[ok].max() if ok.any() else -1)
    print(z.id,z.layer,r.get('nvalid',''),r['bytes_read'],flush=True)
    return r
if __name__=='__main__':
    mode=sys.argv[1]
    with ar.ThreadPoolExecutor(3) as pool:o=list(pool.map(one,tasks(mode)))
    pd.DataFrame(o).to_csv(HERE/('screen.csv' if mode=='check' else 'controls.csv'),index=False)
