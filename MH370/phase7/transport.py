"""Matched tracer check from actual pixel times. No SST data in trajectory integration."""
from exchange import engine,params,hav
from skin import *
from functools import lru_cache
import gc
TARGET=CACHE/'transport';TARGET.mkdir(exist_ok=True)
METHODS=['B15','B16','march','B23','NRT','DM','HY53','HY91']
@lru_cache(34)
def fields(label,day):
    with np.load(DIR/f'{label}{day}.npz') as z:
        x,y,t,s,q=[z[k] for k in ('x','y','t','s','q')]
    ok=np.isfinite(s)&np.isfinite(t)
    return x,y,t,s,np.where(ok&(q>=4),q,0).astype('u1')
def origins(label,day):
    x,y,t,s,q=fields(label,day)
    j,i=np.where((q>=4)&(x[None,:]>=89)&(x[None,:]<=95)&(y[:,None]>=-37.5)&(y[:,None]<=-33.))
    return x[i],y[j],t[j,i].astype('d'),s[j,i],q[j,i]
def lookup(b,X,Y):
    x,y,t,s,q=b
    i=np.rint((X-x[0])*50).astype(int);j=np.rint((Y-y[0])*50).astype(int)
    assert i.min()>=0 and j.min()>=0 and i.max()<len(x) and j.max()<len(y)
    return t[j,i].astype('d'),s[j,i],q[j,i]
def integrate(e,x,y,t,stop,n,sgn=1.):
    # Same spherical midpoint formula as in drift.cpp. Independent h for each observed pixel.
    p=params(x,y,t,'current',capture=-1)
    v=(stop-t)/n
    k=v*sgn*86400/111195.
    for i in range(n):
        u,w=e.velocity(p).T
        mid=p.copy()
        mid[:,0]+=.5*k*u/np.cos(np.deg2rad(p[:,1]))
        mid[:,1]+=.5*k*w
        mid[:,2]+=.5*v
        u,w=e.velocity(mid).T
        p[:,0]+=k*u/np.cos(np.deg2rad(mid[:,1]))
        p[:,1]+=k*w
        p[:,2]+=v
    return p[:,0].copy(),p[:,1].copy()
def predict(field,e,x,y,t,b,days,h=.25):
    # The target image contains multiple scan lines. First advance to the frame median.
    # Then adjust the endpoint to the time at the predicted pixel. No target temperatures used.
    tb=b[2][b[4]>0]
    if not len(tb):return np.full(len(x),np.nan,'f'),np.zeros(len(x),'u1')
    stop=np.full(len(x),np.median(tb),'d')
    sgn=-1. if field.endswith('_rev') else 1.
    X,Y=integrate(e,x,y,t,stop,max(1,round(days/h)),sgn)
    for _ in range(2):
        obs,_,q=lookup(b,X,Y)
        actual=np.where(q>=4,obs,stop)
        X,Y=integrate(e,X,Y,stop,actual,1,sgn)
        stop=actual
    obs,s,q=lookup(b,X,Y)
    # Pixels on boundaries between two satellite passes may have no self-consistent time.
    q=np.where(abs(obs-stop)*1440<=10,q,0)
    return s,q
def generate(field):
    path=TARGET/f'{field}.npz'
    if path.exists():return
    begin=time.perf_counter()
    e=None if field=='base' else engine(field.split('_')[0],jobs=1)
    rows=[]
    for label in ('day','ngt'):
        for day in range(8,23):
            x,y,t,s,q=origins(label,day)
            if len(x)==0:continue
            for lag in (1,2,3,5):
                if day+lag>23:continue
                b=fields(label,day+lag)
                if e is None:
                    t1,s1,q1=lookup(b,x,y)
                    d0=hav(x,y,92.8,-35.6)
                    d1=hav(x,y,91.8,-35.3)
                    rows.append(np.column_stack([np.full(len(x),int(label=='day')),np.full(len(x),day),np.full(len(x),lag),
                        x,y,t,s,q,t1,s1,q1,d0,d1]))
                else:
                    z,k=predict(field,e,x,y,t,b,lag,h=.125 if field.endswith('_half') else .25)
                    rows.append(np.column_stack([z,k]))
    data=np.concatenate(rows).astype('f')
    np.savez_compressed(path,values=data)
    print(field,len(data),round(time.perf_counter()-begin,2),flush=True)
def loadname(name):return np.load(TARGET/f'{name}.npz')['values']
def scores(z,s,g):
    x=s[g].astype('d')
    y=z[g].astype('d')
    delta=y-x[:,None]
    bias=np.median(delta,axis=0)
    err=abs(delta-bias)
    xx=x-x.mean()
    yy=y-y.mean(axis=0)
    corr=(xx[:,None]*yy).mean(axis=0)/np.maximum(xx.std()*yy.std(axis=0),1e-7)
    return dict(mae=abs(delta).mean(axis=0),center_mae=err.mean(axis=0),center_median=np.median(err,axis=0),bias=bias,corr=corr)
def compare(methods,stem):
    u=loadname('base')
    light,day,lag,x,y,t,s,q,t1,s1,q1,d0,d1=u.T
    z=np.stack([np.column_stack([s1,q1])]+[loadname(k) for k in methods],axis=1)
    names=np.array(['static',*methods])
    rows=[]
    tags=10000*light+100*day+lag
    regions=['region','east1','west1b']
    for key in np.unique(tags):
        a=np.flatnonzero(tags==key)
        j=a[0];r=z[a];v=s[a]
        masks=[np.ones(len(a),bool),d0[a]<=100,d1[a]<=100]
        pairs=[('common',np.arange(len(names)))]+[('pair',np.array([0,i])) for i in range(1,len(names))]
        for typ,cols in pairs:
            levels=np.minimum(q[a],np.min(r[:,:,1][:,cols],axis=1))
            points=r[:,:,0][:,cols]
            for status in (4,5):
                for region,mask in zip(regions,masks):
                    ok=(levels>=status)&mask
                    n=ok.sum()
                    if n<50:continue
                    stats=scores(points,v,ok)
                    for k in range(1,len(cols)):
                        b=dict(light='day' if light[j] else 'night',day=int(day[j]),lag=int(lag[j]),model=names[cols[k]],quality=status,
                               region=region,design=typ,n=n,n_start=(mask&(q[a]>=status)).sum(),n_static=(mask&(q[a]>=status)&(q1[a]>=status)).sum())
                        for name,s0 in stats.items():
                            b[name]=s0[k];b[name+'_static']=s0[0]
                        rows.append(b)
    a=pd.DataFrame(rows)
    a['advantage']=a.center_mae_static-a.center_mae
    a['raw_advantage']=a.mae_static-a.mae
    a['dcorr']=a['corr']-a.corr_static
    a['better']=a.advantage>0
    a.to_csv(ROOT/f'{stem}_dates.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    g=a.groupby(['region','quality','design','model']).agg(dates=('n','size'),samples=('n','sum'),better=('better','sum'),avg=('advantage','mean'),
        median=('advantage','median'),raw=('raw_advantage','mean'),baseline=('center_mae_static','mean'),after=('center_mae','mean'),dcorr=('dcorr','mean')).reset_index()
    g.to_csv(ROOT/f'{stem}.csv',index=False,float_format='%.7f')
    print(g.query("region!='west1b' and design=='common' and quality==4").round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='generate':
        for name in sys.argv[2:]:generate(name)
    elif sys.argv[1]=='compare':compare(sys.argv[3:] or METHODS,sys.argv[2])
