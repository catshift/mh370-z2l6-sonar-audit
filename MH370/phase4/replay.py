"""Replay phase 3 with identical random streams and retain late trajectories for all survivors."""
from trackback import d, PH3, HOME
from herbert import CACHE
import numpy as np,pandas as pd,os
from proxy import proxy
base=d.rate
os.chdir(HOME)
def run(tag,wind,seed,rate):
    d.rate=rate
    source=pd.read_csv(PH3/f'timing_{tag}_particles.csv.gz')
    assert np.array_equal(source.south,np.repeat(d.lats,3000))
    rng=np.random.default_rng(seed)
    X=np.array([d.arc(-s,20000) for s in d.lats]).repeat(3000)
    Y=-source.south.to_numpy()
    Y=Y+rng.normal(0,10/111.195,len(Y))
    X=X+rng.normal(0,10/111.195,len(X))/np.cos(np.deg2rad(Y))
    e=source.coefficient.values*np.cos(np.deg2rad(source.angle.values))
    n=source.coefficient.values*np.sin(np.deg2rad(source.angle.values))
    assert np.allclose(source.coefficient,wind)
    sigma=np.sqrt(2*300*.5*86400)/111195
    alive=d.valid(X,Y)
    end=np.full(len(X),508.)
    t=np.arange(268,508.1,.5)
    history=np.full((len(X),len(t),2),np.nan,'f')
    first=np.full(len(X),np.inf)
    for j in range(1016):
        T=(j+1)*.5
        i=np.flatnonzero(alive)
        xx,yy=d.move(X[i],Y[i],T-.5,e[i],n[i],.5)
        yy+=rng.normal(0,sigma,len(i))
        xx+=rng.normal(0,sigma,len(i))/np.cos(np.deg2rad(yy))
        X[i]=xx;Y[i]=yy
        ds=d.hav(xx,yy,55.5,-21.1)
        hit=i[ds<=150];first[hit]=np.minimum(first[hit],T)
        leave=i[~d.valid(xx,yy)]
        alive[leave]=False
        end[leave]=T
        if T>=268:history[i,int((T-268)*2),:]=np.stack([xx,yy],axis=-1)
    assert np.array_equal(end,source.last_day)
    assert np.array_equal(first,source.first150)
    xe=np.abs(source.final_lon-X).max()
    ye=np.abs(source.final_lat-Y).max()
    assert max(xe,ye)<5.01e-6
    xx,yy=history[:,-41:].transpose((2,0,1))
    recent=np.min(np.where(np.isfinite(xx),d.hav(xx,yy,55.5,-21.1),np.inf),axis=1)
    keep=recent<=800
    print(tag,xe,ye,'within 800km',keep.sum(),flush=True)
    np.savez_compressed(HOME/f'replay_{tag}.npz',id=np.flatnonzero(keep),t=t,
                        xy=history[keep],lat=source.south.to_numpy()[keep],end=end[keep],survived=alive[keep])
    return dict(tag=tag,N=len(X),max_lon_error_deg=xe,max_lat_error_deg=ye,first_time_mismatch=(first!=source.first150).sum(),near800=keep.sum(),survived=alive.sum())
if __name__=='__main__':
    results=[run('proxy',.012,292015,proxy),run('fast',.03,290715,base)]
    pd.DataFrame(results).to_csv(HOME/'replication.csv',index=False)
