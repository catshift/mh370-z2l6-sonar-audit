"""Evaluate eight regional ocean fields against velocities from individual Argo surface cycles."""
from argo import *
from exchange import engine,params,hav,T0,T1
from pyproj import Geod
GEOD=Geod(ellps='WGS84')
FIELDS=['B15','B16','march','B23','DM','NRT','HY53','HY91']
def read():
    files=pd.read_csv(ROOT/'argo_sources.csv')
    rows=[]
    for q in files.iloc[2:].itertuples():
        p=A/Path(q.source).name
        assert hashlib.sha256(p.read_bytes()).hexdigest()==q.sha256
        uid=int(p.name.split('_')[0])
        with Dataset(p) as z:
            ver=chartostring(z['FORMAT_VERSION'][:]).item().strip()
            assert z['JULD'].units.startswith('days since 1950-01-01')
            assert chartostring(z['REFERENCE_DATE_TIME'][:]).item()=='19500101000000'
            t=z['JULD'][:].filled(np.nan)-23442
            x=z['LONGITUDE'][:].filled(np.nan)
            y=z['LATITUDE'][:].filled(np.nan)
            ok=(t>=-3)&(t<26)&(x>81)&(x<105)&(y>-46)&(y<-24)
            if ver!='2.2':ok&=z['MEASUREMENT_CODE'][:].filled(-1)==703
            def val(k):return z[k][:].filled(b'-').astype('U1')[ok]
            r=pd.DataFrame(dict(uid=uid,cycle=z['CYCLE_NUMBER'][:].filled(-1)[ok],src=p.name,version=ver,
                t=t[ok],x=x[ok],y=y[ok],loc=val('POSITION_ACCURACY'),qc=val('POSITION_QC'),tqc=val('JULD_QC')))
            if len(r):rows.append(r)
    f=pd.concat(rows,ignore_index=True)
    cols=['uid','cycle']
    f=f[f.src==f.groupby(cols).src.transform('min')].copy()
    f=f.sort_values([*cols,'t']).drop_duplicates([*cols,'t'])
    assert f.groupby(cols).src.nunique().max()==1 and not f.duplicated([*cols,'t']).any()
    f.to_csv(ROOT/'argo_fixes.csv.gz',index=False,float_format='%.10f',compression=dict(method='gzip',mtime=0))
    return f
def slope(t,x):
    dt=t-t.mean()
    return (dt[:,None]*(x-x.mean(0))).sum(0)/np.sum(dt**2)
def fit(t,x,y):
    az,_,d=GEOD.inv(np.full_like(x,x[0]),np.full_like(y,y[0]),x,y)
    xy=np.c_[d*np.sin(np.deg2rad(az)),d*np.cos(np.deg2rad(az))]
    v=slope(t,xy)
    se=np.linalg.norm(xy-xy.mean(0)-v*(t-t.mean())[:,None],axis=1)
    i,j=np.triu_indices(len(t),1)
    robust=np.median((xy[j]-xy[i])/(t[j]-t[i])[:,None],axis=0)
    return v,xy[-1]/(t[-1]-t[0]),robust,np.mean(se**2)**.5
def integrate(t,w):
    return slope(t,np.vstack([np.zeros(2),np.cumsum(.5*(w[1:]+w[:-1])*np.diff(t)[:,None],axis=0)]))
def selections(f):
    ok=(f.version!='2.2')&f.qc.isin(['1','2'])&f.tqc.isin(['1','2'])
    return {'primary':ok&f['loc'].isin(list('123G')),'strict':ok&f['loc'].isin(list('23G')),
            'relaxed':ok&f['loc'].isin(list('0123GAB')),'legacy':(f.version=='2.2')&f['loc'].isin(list('123G'))}
def evaluate(f):
    f=f.reset_index(drop=True)
    f['supported']=True
    w={}
    for key in FIELDS:
        e=engine(key)
        left,bottom,right,top=e.extent
        q=(f.x>left)&(f.x<right)&(f.y>bottom)&(f.y<top)&(f.t>=max(e.start,0))&(f.t<=min(e.end,23))
        f['supported']&=q
        for drift in ['current','wind005','stokes']:
            v=np.full((len(f),2),np.nan)
            a=f.loc[q]
            p=params(a.x,a.y,a.t,drift)
            v[q]=e.velocity(p)
            assert np.isfinite(v[q]).all()
            w[key,drift]=v
        del e
    r=[];a=[]
    for case,ok in selections(f).items():
        for (uid,cycle),p in f[ok].groupby(['uid','cycle']):
            h=p.t.to_numpy()
            hours=24*np.ptp(h)
            test=len(p)>=4 and 6<=hours<=26 and p.supported.all()
            if (h.min()>24 or h.max()<0):continue
            a.append(dict(case=case,uid=uid,cycle=cycle,n=len(p),hours=hours,source=p.src.iloc[0],supported=p.supported.all(),used=test))
            if not test:continue
            assert (np.diff(h)>0).all()
            t=(h-h[0])*86400
            v,ep,th,rms=fit(t,p.x.to_numpy(),p.y.to_numpy())
            x,y=p.x.mean(),p.y.mean()
            assert np.allclose(integrate(t,np.ones((len(p),2))),1.)
            for (field,drift),values in w.items():
                z=integrate(t,values[p.index])
                r.append(dict(case=case,uid=uid,cycle=cycle,source=p.src.iloc[0],n=len(p),lon=x,lat=y,km=hav(x,y,92.8,-35.6),
                   begin=h[0],end=h[-1],hours=hours,main=h[0]>=T0 and h[-1]<=T1,obs_e=v[0],obs_n=v[1],scatter_m=rms,
                   ep_e=ep[0],ep_n=ep[1],ts_e=th[0],ts_n=th[1],field=field,drift=drift,model_e=z[0],model_n=z[1],
                   err=np.linalg.norm(z-v),err_ep=np.linalg.norm(z-ep),err_ts=np.linalg.norm(z-th),stationary=np.linalg.norm(v)))
    pd.DataFrame(a).to_csv(ROOT/'argo_cycles.csv',index=False,float_format='%.7f')
    df=pd.DataFrame(r)
    df.to_csv(ROOT/'argo_velocity.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    return df
def summary(df):
    rows=[]
    for main in (True,False):
        u=df[df.main] if main else df
        for (case,drift),a in u.groupby(['case','drift']):
            ref=a[a.field=='march'].groupby('uid').err.mean()
            i=np.random.default_rng(1086).integers(0,len(ref),(10000,len(ref)))
            for field,b in a.groupby('field'):
                q=b.groupby('uid')[['err','err_ep','err_ts','stationary']].mean()
                assert q.index.equals(ref.index)
                z=q.err-ref
                lo,hi=np.percentile(z.to_numpy()[i].mean(axis=1),[2.5,97.5])
                rows.append(dict(main=main,case=case,field=field,drift=drift,cycles=len(b),floats=len(q),closest=b.km.min(),
                       err=q.err.mean(),median=q.err.median(),err_ep=q.err_ep.mean(),err_ts=q.err_ts.mean(),stationary=q.stationary.mean(),
                       diff=z.mean(),lo=lo,hi=hi))
    s=pd.DataFrame(rows)
    s.to_csv(ROOT/'argo_summary.csv',index=False,float_format='%.9f')
    print(s.query('case=="primary" and drift=="current"')[['main','field','cycles','floats','closest','err','err_ts','stationary','lo','hi']].round(3).to_string(index=False))
    print(df.query('case=="primary" and drift=="current" and field=="march"').nsmallest(6,'km')[['uid','cycle','begin','hours','n','km','obs_e','obs_n','model_e','model_n']].round(3).to_string(index=False))
if __name__=='__main__':summary(evaluate(read()))
