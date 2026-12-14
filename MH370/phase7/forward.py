"""Forward transport from fixed and gridded origins to the Pleiades viewing time."""
from ocean import ROOT
import numpy as np,pandas as pd
import time,math,sys,shapely as sh
import registration as ga
from engine import Engine,params,flow,models,hav
from functools import lru_cache
from pathlib import Path
from scipy.spatial import cKDTree
from pyproj import Transformer
CACHE=ga.CACHE
T0=(19*60+29)/86400.
T1=15+4/24.
FLOWS={'passive':flow(),'wind12':flow(.012),'wind30':flow(.03),'stokes':flow(wave=1),'wind20':flow(.02),'wind05':flow(.005)}
MAIN=list(FLOWS)[:3]
COUNT=100000
def named():
    items={'east1':(92.8,-35.6),'west1a':(92.6,-34.7),'west1b':(91.8,-35.3),
           'flight37':(88.86,-37.75),'slope34':(93.84,-34.52),'review':(95.30,-33.177)}
    p6=ROOT.parent/'phase6'
    for p in pd.read_csv(p6/'void_ranking.csv').itertuples():
        if p.id in ('B0001','B0006','B0011','B0014','B0047','B0049','B0050'):items[p.id]=(p.x,p.y)
    for p in pd.read_csv(p6/'isolation.csv.gz',nrows=80).itertuples():
        if p.number in (1,2,6,10,15,26,34,71):items[f'I{p.number:04d}']=(p.x,p.y)
    return items
def run(e,x,y,model,K=250,seed=27012,dt=.25,end=T1,start_key=0):
    u=np.broadcast_arrays(x,y)[0]
    w=FLOWS[model] if isinstance(model,str) else model
    p=params(x,y,T0,w,K=K,capture=-1,key=np.arange(start_key,start_key+u.size))
    steps=round((end-T0)/dt)
    z,_=e.positions(p,end-T0,h=(end-T0)/steps,seed=seed)
    assert not z[:,3].any()
    return z[:,:2]
@lru_cache(None)
def components():
    t=ga.objects()
    # Converting the polygon to lon/lat avoids projecting out-of-footprint trajectories.
    groups={}
    for i,p in ga.patches().items():
        g=sh.Polygon(np.column_stack(ga.ll(*sh.get_coordinates(p).T)))
        sh.prepare(g)
        points=t[t.scene==i]
        groups[i]=(g,points)
    return groups
def arrivals(a,n,detail=False):
    lon,lat=a.T
    bins=len(a)//n
    assert bins*n==len(a)
    out={}
    def binby(i):return np.bincount(i//n,minlength=bins)
    for i,(g,pts) in components().items():
        left,bottom,right,top=g.bounds
        ix=np.flatnonzero((lon>=left)&(lon<=right)&(lat>=bottom)&(lat<=top))
        ok=ix[sh.contains_xy(g,lon[ix],lat[ix])]
        out[f'f{i}']=binby(ok)
        if detail:
            for k in [4,5]:
                q=pts[pts.rating>=k]
                d=np.full(len(ok),np.inf)
                for p in q.itertuples():d=np.minimum(d,hav(lon[ok],lat[ok],p.lon,p.lat))
                for r in [2,5,10]:
                    out[f'f{i}_r{k}_{r}']=binby(ok[d<=r])
    df=pd.DataFrame(out)
    assert (df[['f1','f2','f3','f4']].sum(axis=1)<=n).all()
    return df
def named_run(jobs=5):
    t=time.perf_counter();data=[]
    for field,values in [('march',[250,0,100,500,1000]),('first',[250])]:
        e=Engine(field,jobs=jobs)
        for K in values:
            for j,(name,(x,y)) in enumerate(named().items()):
                if K!=250 and j>=6:continue
                for m in list(FLOWS)[:4]:
                    n=COUNT if K else 1
                    seed=27012+127*j
                    z=run(e,np.full(n,x),np.full(n,y),m,K=K,seed=seed)
                    d=arrivals(z,n,True).iloc[0].to_dict()
                    data.append(dict(site=name,lon=x,lat=y,field=field,K=K,n=n,model=m,seed=seed,
                                     mean_x=z[:,0].mean(),mean_y=z[:,1].mean(),**d))
                if j<3 and K==250:print(field,name,[(r['model'],r['f1'],r['f2'],r['f3'],r['f4']) for r in data[-4:]],flush=True)
            print('done',field,K,len(data),round(time.perf_counter()-t,2),flush=True)
            pd.DataFrame(data).to_csv(CACHE/'named.csv',index=False,float_format='%.7f')
    pd.DataFrame(data).to_csv(ROOT/'named.csv',index=False,float_format='%.7f')
def lattice():
    y,x=np.mgrid[-340:281:10,-230:421:10]
    x=x.ravel();y=y.ravel()
    lon,lat=ga.ll(x,y)
    return pd.DataFrame(dict(id=np.arange(len(x)),east=x,north=y,lon=lon,lat=lat))
def sweep(field='march',n=4096,K=250,jobs=5,seed=28705):
    from exchange import engine
    e=engine(field,jobs=jobs)
    t=time.perf_counter()
    folder=CACHE/f'{field}-{K}-{n}-{seed}'
    folder.mkdir(exist_ok=True)
    coords=lattice()
    frames=[]
    for m in list(FLOWS)[:4]:
        for j in range(0,len(coords),20):
            p=coords.iloc[j:j+20].reset_index(drop=True)
            path=folder/f'{m}_{j}.csv'
            if path.is_file():r=pd.read_csv(path)
            else:
                z=run(e,np.repeat(p.lon.to_numpy(),n),np.repeat(p.lat.to_numpy(),n),m,K=K,seed=seed,start_key=j*n)
                v=arrivals(z,n,True)
                r=pd.concat([p,v],axis=1).assign(model=m,field=field,K=K,n=n,seed=seed)
                r.to_csv(path.with_suffix('.tmp'),index=False,float_format='%.8f')
                path.with_suffix('.tmp').replace(path)
            frames.append(r)
            if j%500==0:print(field,m,j,round(time.perf_counter()-t,2),flush=True)
    s=pd.concat(frames,ignore_index=True)
    assert len(s)==4*len(coords)
    s.to_csv(ROOT/f'grid_{field}_{K}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    print('grid',len(s)*n,round(time.perf_counter()-t,2),flush=True)
if __name__=='__main__':
    if 'named' in sys.argv:named_run()
    else:sweep(*sys.argv[1:])
