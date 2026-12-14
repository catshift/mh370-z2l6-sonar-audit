"""Retrodict known buoy positions. Only observed final position and drogue state drive kinematics."""
from pathlib import Path
import sys,os
import numpy as np,pandas as pd
from sst import SST,HOME
PH3=HOME.parent/'phase3'
sys.path.insert(0,str(PH3))
old=Path.cwd()
import drift as d
d.setup()
os.chdir(old)
def series():
    id,t,x,y,loss=np.load(PH3/'buoys.npz')['obs'].T
    t=(t-1394236800)/86400
    loss=(loss-1394236800)/86400
    g=np.load(HOME/'gdp_sst.npz')
    sea=SST()
    T=g['temp']
    E=g['err']
    q=sea(t,y,x)
    ok=np.isfinite(T+q)&(E<1)
    row=dict(n=ok.sum(),n_id=len(np.unique(id[ok])),corr=np.corrcoef(q[ok],T[ok])[0,1])
    for k,v in zip(['p05','median','p95'],np.quantile(T[ok]-q[ok],[.05,.5,.95])):row[k]=v
    pd.DataFrame([row]).to_csv(HOME/'unit_check.csv',index=False)
    t0=(t>=268)&(t<=508)&(t%1==0)
    return pd.DataFrame(dict(id=id.astype(int),t=t.astype(int),lon=x,lat=y,temperature=np.where(ok,T,np.nan),loss=loss))[t0]
def samples(df,dur):
    # Most recent complete track at integer days, at least 90 percent temperatures present.
    for tag,track in df.groupby('id'):
        tr=track.copy().reset_index(drop=True)
        good=(tr.lon>45)&(tr.lon<112)&(tr.lat>-45.9)&(tr.lat<-10.9)
        tr['in_region']=good
        tr['has_T']=tr.temperature.notna()
        days=tr.t.to_numpy()
        ends=np.flatnonzero((tr.t-tr.t.shift(dur)==dur)&(tr.in_region.rolling(dur+1).sum()==dur+1)&
                             (tr.has_T.rolling(dur+1).mean()>=.9)&((tr.loss<tr.t-dur-1)|(tr.loss>tr.t+1)))
        if not len(ends):continue
        i=ends[-1]
        a=tr.iloc[i-dur:i+1]
        assert (np.diff(a.t)==1).all()
        yield tag,a
def backward(x0,y0,end,days,wind,N,K,rng):
    dt=.5
    sigma=np.sqrt(2*K*dt*86400)/111195
    X=np.full(N,x0)
    Y=np.full(N,y0)
    alive=d.valid(X,Y)
    positions=np.full((2,N,days+1),np.nan,dtype='f')
    positions[:,:,-1]=np.array([X,Y])
    for j in range(days*2):
        xx,yy=d.move(X,Y,end-j*dt,wind,0,-dt)
        Y=yy+rng.normal(0,sigma,N)
        X=xx+rng.normal(0,sigma,N)/np.cos(np.deg2rad(Y))
        alive&=d.valid(X,Y)
        if j%2:positions[:,:,-2-j//2]=np.array([X,Y])
    return positions[:,alive]
def estimate(out,key,ix,X,Y,lon,lat):
    x,y=np.median(X[ix,0]),np.median(Y[ix,0])
    out[key]=d.hav(lon,lat,x,y)
    out[key+'_ew']=d.hav(lon,lat,x,lat)
    out[key+'_ns']=d.hav(lon,lat,lon,y)
    out[key+'_r80']=np.percentile(d.hav(X[ix,0],Y[ix,0],x,y),80)
    out[key+'_contains80']=out[key]<=out[key+'_r80']
def experiment(durations=(45,90,154),N=1200,K=300,seed=62015):
    df=series()
    sea=SST()
    out=[]
    for dur in durations:
        runs=list(samples(df,dur))
        print(dur,'buoys',len(runs),flush=True)
        for tag,a in runs:
            rng=np.random.default_rng([seed,dur,tag])
            start=a.iloc[0]
            end=a.iloc[-1]
            free=end.loss<start.t-1
            r=dict(id=tag,days=dur,free=bool(free),start_day=start.t,end_day=end.t,valid_t=a.temperature.count(),
                   start_lon=start.lon,start_lat=start.lat,end_lon=end.lon,end_lat=end.lat,
                   static=d.hav(start.lon,start.lat,end.lon,end.lat))
            X,Y=backward(end.lon,end.lat,end.t,dur,.01 if free else 0,N,K,rng)
            r['completed']=len(X)
            out.append(r)
            if len(X)<N*.25:continue
            tt=a.t.to_numpy()
            model=sea(tt[None,:],Y,X)
            obs=a.temperature.to_numpy()
            mask=np.isfinite(obs)
            delta=model[:,mask]-obs[None,mask]
            assert np.isfinite(delta).all()
            top=max(10,round(.05*len(X)))
            scores={'absolute':np.mean(delta**2,axis=1),
                    'shape':delta.std(axis=1),
                    'reverse':np.mean((model[:,mask]-obs[mask][None,::-1])**2,axis=1),
                    'early':np.mean(delta[:,:min(5,delta.shape[1])]**2,axis=1)}
            # Artificial thermal error and only 49 unevenly spaced dates, both deliberately optimistic.
            sparse=pd.read_csv(HOME/'anchor_days.csv')['day'].to_numpy()
            ix=np.unique(np.rint(sparse*dur/153).astype(int))
            ix=ix[np.isfinite(obs[ix])]
            noisy=obs[ix]+rng.normal(0,.45,len(ix))+rng.normal(0,.6)
            scores['sparse']=np.mean((model[:,ix]-noisy[None,:])**2,axis=1)
            estimate(r,'all',np.arange(len(X)),X,Y,start.lon,start.lat)
            for method,s in scores.items():
                ix=np.argsort(s,kind='stable')[:top]
                estimate(r,method,ix,X,Y,start.lon,start.lat)
        print('retained',sum('all' in q and q['days']==dur for q in out),flush=True)
    return pd.DataFrame(out)
def summarize(test,filename):
    rows=[]
    methods=['all','absolute','shape','early','reverse','sparse']
    for dur,g in test.groupby('days'):
        ok=g.dropna(subset=methods)
        idx=np.random.default_rng([dur,2026]).integers(len(ok),size=(5000,len(ok)))
        for k in methods:
            v=ok[k].to_numpy()
            diff=ok['all'].to_numpy()-v
            a,b=np.percentile(np.median(diff[idx],axis=1),[2.5,97.5])
            rows.append(dict(days=dur,method=k,sample=len(g),used=len(ok),free=int(ok.free.sum()),
                        static=ok.static.median(),km=np.median(v),ew=ok[k+'_ew'].median(),ns=ok[k+'_ns'].median(),
                        improvement_median=np.median(diff),lo=a,hi=b,better=(diff>0).sum(),
                        coverage80=np.mean(ok[k+'_contains80'].to_numpy(dtype=float)),radius80=ok[k+'_r80'].median()))
    out=pd.DataFrame(rows)
    out.to_csv(HOME/filename,index=False,float_format='%.5f')
    print(out.round(2).to_string(index=False))
if __name__=='__main__':
    for k,N,K,seed in [('primary',1200,300,62015),('wide',1200,1000,15062)]:
        test=experiment(N=N,K=K,seed=seed)
        test.to_csv(HOME/('buoy_errors_'+k+'.csv'),index=False,float_format='%.5f')
        summarize(test,'buoy_scores_'+k+'.csv')
