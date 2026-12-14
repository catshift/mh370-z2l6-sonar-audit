"""Forward ensembles to the date of the Réunion flaperon discovery. No backward conditioning."""
from engine import *
from pathlib import Path
import os,hashlib,json
from datetime import date
sys.path.insert(0,str(HOME.parent))
cwd=Path.cwd()
from analysis import arc
os.chdir(cwd)
T0=(19*60+29)/86400
NOMINAL=(55.67,-20.93)
TEND=508.25
assert (date(2015,7,29)-date(2014,3,8)).days==508
LATS=[26,27,28,29,30,31,32,33,33.4,34,34.25,35,36,37,37.5,38,38.25,39,39.5,40]
MODELS=['extra20','extra10','total20','wave20','wave10','waveTotal20','fast','wind012','stokes']
BATCH=5000
def source(south,n,seed=4386,key0=0,ft=20000,sig=10.):
    x0=arc(-south,ft)
    rng=np.random.default_rng([seed,round(100*south)])
    noise=rng.standard_normal((key0+n,2))[key0:]*sig
    return x0+noise[:,0]/(111.32*np.cos(np.deg2rad(south))),-south+noise[:,1]/110.9
def start(south,n,key0,model,seed=4386,K=300,capture=1,ft=20000,sig=10.):
    x,y=source(south,n,seed,key0,ft,sig)
    keys=np.arange(key0,key0+n)+round(south*100)*10000000
    return params(x,y,T0,model,K=K,capture=capture,key=keys)
def arrivals(z):
    v={}
    x,y,t,code=z[:,:4].T
    island=code==4
    near=hav(x,y,*NOMINAL)
    for label,mask in [('land',island),('ref15',island&(near<=15)),('ref25',island&(near<=25)),('ne',island&(x>=55.5)&(y>=-21.1))]:
        v[label]=int(mask.sum())
        for days in [7,20,90,180]:
            v[label+('_' if label.startswith('ref') else '')+str(days)]=int((mask&(t>=TEND-days)).sum())
    v.update(exit=int((code<0).sum()),wet=int((code==0).sum()),any_land=int((code>0).sum()),
             maur=int((code==5).sum()),mad=int((code==3).sum()),aus=int((code==2).sum()))
    assert v['wet']+v['any_land']+v['exit']==len(z)
    return v
def proximity(z,h,t):
    # Evaluate daily snapshots and the actual ending event. Censored after beaching or domain exit.
    x,y=NOMINAL
    close=(np.abs(h[:,:,0]-x)<=1.6)&(np.abs(h[:,:,1]-y)<=1.5)
    j,i=np.where(close)
    d=hav(h[j,i,0],h[j,i,1],x,y)
    i=np.r_[i,np.arange(len(z))];d=np.r_[d,hav(z[:,0],z[:,1],x,y)]
    day=np.r_[t[j],z[:,2]]
    valid=(z[i,3]>=0)|(day<z[i,2])
    result={};extra=[]
    for threshold in (50,150):
        first=np.full(len(z),np.inf);last=np.full(len(z),-np.inf)
        ok=valid&(d<=threshold)
        np.minimum.at(first,i[ok],day[ok]);np.maximum.at(last,i[ok],day[ok])
        result[f'pass{threshold}']=int(np.isfinite(first).sum())
        for days in [7,20,90]:
            result[f'near{threshold}_{days}']=int((last>=TEND-days).sum())
            result[f'first{threshold}_{days}']=int(((first>=TEND-days)&np.isfinite(first)).sum())
        extra.extend([first,last])
    return result,np.column_stack(extra)
def group(engine,south,model,folder,n=20000,seed=4386,K=300,capture=1,ft=20000,sig=10.,dt=.25,save=True):
    end=TEND+T0
    assert n%BATCH==0 and np.isclose(round(TEND/dt)*dt,TEND)
    path=folder/f'{model}_{south:.2f}.json'
    record=dict(south=south,model=model,n=n,seed=seed,K=K,capture=capture,ft=ft,sig=sig,dt=dt,grid=int(engine.cfg[24]))
    if path.is_file():
        s=json.loads(path.read_text())
        assert all(s[k]==v for k,v in record.items())
        return s
    saved=[];meta=[];nested=[];settled=[]
    for a in range(0,n,BATCH):
        p=start(south,BATCH,a,model,seed,K,capture,ft,sig)
        z,h=engine.positions(p,TEND,h=dt,stride=round(1/dt),seed=seed+391)
        t=np.arange(len(h))+T0
        assert np.isclose(t[-1],508+T0)
        closest,extra=proximity(z,h,t)
        stats=arrivals(z)|closest
        for k,v in stats.items():record[k]=record.get(k,0)+v
        if save:
            # All actual beach hits and all still-near positions in the last 20 days.
            sel=(z[:,3]==4)|(extra[:,3]>=TEND-20)
            saved.append(h[258:,sel].transpose(1,0,2).copy())
            datum=np.column_stack((p[:,12],p[:,0:2],z,extra))
            meta.append(datum[sel])
            # Wet positions at the regional split (day 447); the global termination is a paired control.
            inside=(h[447,:,0]>48.5)&(h[447,:,0]<71.5)&(h[447,:,1]>-30.5)&(h[447,:,1]<-13.5)
            # Later entrants via another boundary are not in this conditional comparison.
            nested.append(np.column_stack((datum[inside],h[447,inside])))
            settled.append(z[z[:,3]==4,:3])
    if save:
        np.savez_compressed(path.with_suffix('.npz'),history=np.concatenate(saved),meta=np.concatenate(meta),
                             nested=np.concatenate(nested),beached=np.concatenate(settled))
    path.write_text(json.dumps(record,indent=2))
    return record
def baseline(n=20000,tag='main',jobs=6,models=MODELS,sources=LATS,**kw):
    e=Engine('first',jobs=jobs,grid=kw.pop('grid',100))
    folder=CACHE/f'run_{tag}';folder.mkdir(exist_ok=True)
    print('RUN',tag,kw,n,flush=True)
    rows=[];t0=time.time()
    for model in models:
        for south in sources:
            s=group(e,south,model,folder,n,**kw)
            rows.append(s)
            print(model,south,s['land'],s['land20'],s['ref15_20'],s['near50_20'],round(time.time()-t0,2),flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(HOME/f'reunion_{tag}.csv',index=False,float_format='%.7g')
    return df
if __name__=='__main__':
    if 'probe' in sys.argv:
        baseline(5000,'probe',models=['extra20','wave20'],sources=[30,34.25,37.5])
    else:baseline()
