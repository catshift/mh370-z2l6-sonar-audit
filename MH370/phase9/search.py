"""Geographic intersections, by day. Not a detection model."""
from sar_fields import *
from engine import Engine,params,models,flow
import grid as geo
from grid import ROOT,np,pd,sh,GEOD
from functools import lru_cache
from pyproj import CRS,Transformer
from shapely.ops import transform
from itertools import product
import time
T=1169.416/86400.
FLOWS={'water':flow(),'half':flow(.005),'low':flow(.012),'medium':flow(.02),
       'high':flow(.03),'stokes':flow(wave=1.),'left':flow(.012,20.),'right':flow(.012,-20.),
       'flap':flow(wave=1.,extra=.1,angle=20.),'fast':flow(.033,18.)}
FIELDS=['sar','full','B15','B16','B23','NRT','DM']
NX=81
DAYS=np.arange(11,53)
LATITUDES=(21.,26.,32.5,34.,38.,40.,41.)
LOCAL=ROOT/'.cache'
@lru_cache(3)
def engine(field='sar'):
    if field in ('sar','full'):return Engine(field,jobs=7)
    assert field in FIELDS
    e=Engine('sar',jobs=7)
    e.water,w=fields.load('current','sar'+field)
    a=e.a
    e.w=w
    e.start=max(w[3]-.5/w[4],a[3])
    e.end=min(w[3]+(w[0]-.5)/w[4],a[3]+a[0]/a[4])
    e.extent=tuple(np.round([max(w[7],a[7]),max(w[5],a[5]),min(z[7]+(z[2]-1)/z[8] for z in [w,a]),
                             min(z[5]+(z[1]-1)/z[6] for z in [w,a])],4))
    e.cfg[:9]=w;e.cfg[18:22]=e.extent
    assert e.start<=0. and e.end>=53. and e.extent[0]<=69 and e.extent[1]<=-49.
    return e
@lru_cache(2)
def releases(N=40):
    # Equally spaced in latitude on the reference curve, not uniform by sea area or probability.
    s,r=np.meshgrid(21.+(np.arange(N*20)+.5)/N,np.linspace(-50.,50.,NX),indexing='ij')
    s,r=s.ravel(),r.ravel()
    x,y=geo.pos(s,r)
    return s,r,x,y
@lru_cache(1)
def news():
    return pd.read_csv(ROOT/'daily.csv').set_index('day')
def buffer(p,m):
    if not m:return p
    y,x=p.centroid.y,p.centroid.x
    local=CRS.from_proj4(f'+proj=aeqd +lat_0={y} +lon_0={x} +ellps=WGS84 +units=m')
    f=Transformer.from_crs('EPSG:4326',local,always_xy=True)
    i=Transformer.from_crs(local,'EPSG:4326',always_xy=True)
    g=transform(f.transform,sh.segmentize(p,.05))
    return transform(i.transform,g.buffer(m))
@lru_cache(12)
def shapes(scheme='active',km=0.):
    dups=set(pd.read_csv(ROOT/'duplicates.csv').fid)
    shapes={}
    for d,parts in geo.parts().items():
        a=news().loc[d]
        if scheme!='raw' and a.area==0:continue
        if scheme=='close' and (a.ratio<.8 or a.ratio>1.25):continue
        if scheme=='dedup':parts=[(i,s,p) for i,s,p in parts if i not in dups]
        p=sh.union_all([geo.via_geodesic(g) if scheme=='geodesic' else g for i,s,g in parts])
        p=buffer(p,km*1000.)
        if p.is_empty:continue
        assert p.is_valid
        sh.prepare(p);shapes[d]=(p,p.bounds)
    return shapes
def hit(x,y,part):
    p,(u,v,w,z)=part
    f=(x>=u)&(y>=v)&(x<=w)&(y<=z)
    if f.any():f[f]=sh.intersects_xy(p,x[f],y[f])
    return f
def encounter(history,scheme='active',km=0.,quarter=1,min_day=1,shift=0):
    result=np.zeros((len(DAYS),history.shape[1]),bool)
    for d,part in shapes(scheme,km).items():
        j=(d-min_day+shift)*4+quarter
        assert 0<=j<len(history)
        result[d-11]=hit(*history[j].T,part)
    return result
def run(x,y,field='sar',model='low',K=0,seed=90370,h=.25,days=53.,first=0,key=None):
    w=FLOWS[model] if isinstance(model,str) else model
    p=params(x,y,T,w,K=K,capture=1,key=key)
    e=engine(field)
    z,a=e.positions(p,days=days,h=h,stride=round(.25/h),first=round(first/h),seed=seed)
    return z,a
def variations(a,detailed):
    b=encounter(a)
    yield 'active',b
    if not detailed:return
    for scheme in ['raw','dedup','geodesic','close']:
        c=encounter(a,scheme)
        if scheme=='raw':assert not (b&~c).any()
        if scheme in ('dedup','close'):assert not (c&~b).any()
        yield scheme,c
    for km in [-15.,-5.,5.,15.,30.]:
        c=encounter(a,km=km)
        if km<0:assert not (c&~b).any()
        else:assert not (b&~c).any()
        yield 'buf'+str(int(km)),c
    for q in [0,2,-4,4]:
        c=encounter(a,quarter=q if q>=0 and q<3 else 1+q)
        yield {0:'00',2:'12',-4:'prior',4:'after'}[q],c
        if q==0:early=c
        if q==2:
            yield 'any_light',early|b|c
            yield 'all_light',early&b&c
def designs(field):
    primary=['water','low','high','stokes']
    extended=['medium','half','right','left','fast','flap']
    for model in primary+extended:
        for k in (0,250):
            yield field,model,k,90370,.25
    for k in (50,100,500,1000):
        yield field,'low',k,90370,.25
    yield field,'low',250,19370,.25
    yield field,'low',0,90370,.125
def case(field,model,K,seed,h):
    return f'{field}_{model}_{K}_{seed}_{round(1000*h)}'
def produce(config):
    s,r,x,y=releases()
    key=case(*config)
    field,model,K,seed,h=config
    start=time.perf_counter()
    folder=LOCAL/'search'
    folder.mkdir(exist_ok=True)
    file=folder/(key+'.npz')
    if file.exists():return
    z,a=run(x,y,*config)
    out=dict(status=z[:,3].astype('u1'))
    # Bit j in a day is the j-th origin in releases().
    for k,b in variations(a,model in ['water','low','high','stokes'] and K in [0,250] and h==.25 and seed==90370):
        out[k]=np.packbits(b,axis=1)
    np.savez_compressed(file,**out)
    print(key,round(time.perf_counter()-start,2),np.sum(z[:,3]!=0),np.sum(np.unpackbits(out['active'],axis=1).any(0)),flush=True)
def read(config):
    return np.load(LOCAL/'search'/(case(*config)+'.npz'))
def main(args):
    for field in args:
        for spec in designs(field):produce(spec)
if __name__=='__main__':main(sys.argv[1:] or FIELDS)
