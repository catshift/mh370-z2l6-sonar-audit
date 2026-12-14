"""Hold wind, swell, diffusion and start time fixed while changing one current product."""
from forward import *
from netCDF4 import Dataset,num2date
import imos,legacy,hycom
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import convolve
from datetime import datetime
from functools import lru_cache
SCALE=3.051851e-4
def time_axis(t):
    d=num2date(t[:],t.units)
    return np.array([(datetime(v.year,v.month,v.day,v.hour,v.minute,v.second)-imos.T0).total_seconds()/86400 for v in d])
def imos_load(mode):
    days=list(range(-1,25))
    values=[];days0=[]
    for day in days:
        with Dataset(imos.nc(mode,day)) as f:
            v=f.variables
            x=v['LONGITUDE'][:].filled(np.nan);y=v['LATITUDE'][:].filled(np.nan)
            i=(x>=82.9)&(x<=103.1);j=(y>=-44.1)&(y<=-25.9)
            days0.extend(time_axis(v['TIME']))
            data=[]
            for k in ['UCUR','VCUR']:
                a=v[k][0,j,i]
                # In DM03 zero is also the fill value. All isolated zeros in the open-water patch
                # can be treated as zero, with an optional interpolation check below.
                if np.ma.getmaskarray(a).any():
                    assert mode=='DM' and v[k]._FillValue==0 and np.ma.getmaskarray(a).sum()<40
                data.append(a.filled(0.))
            values.append(np.stack(data,axis=-1))
    assert np.allclose(days0,days)
    return np.array(days0),y[j],x[i],np.stack(values)
def bran_load(ver):
    fields=[]
    for k in ('u','v'):
        with Dataset(legacy.path(ver,k)) as f:
            v=f.variables;a=v[k]
            dt,dz,dy,dx=a.dimensions
            t=time_axis(v[dt]);y=v[dy][:].filled(np.nan);x=v[dx][:].filled(np.nan)
            assert np.isclose(v[dz][0],2.5)
            fields.append(a[:,0].filled(np.nan).astype(float))
    return t,y,x,np.stack(fields,axis=-1)
def hycom_load(ver):
    values=[];times=[]
    for _,p,*_ in hycom.jobs(ver):
        with Dataset(p) as f:
            v=f.variables
            t=time_axis(v['time']);y=v['lat'][:].filled(np.nan);x=v['lon'][:].filled(np.nan)
            times.append(t)
            values.append(np.stack([v[k][:,0].filled(np.nan).astype(float) for k in ['water_u','water_v']],axis=-1))
    return np.concatenate(times),y,x,np.concatenate(values)
def source(kind):
    if kind in ('DM','NRT'):return imos_load(kind)
    if kind.startswith('HY'):return hycom_load(kind[2:])
    if kind.startswith('B'):return bran_load(kind[1:])
    raise ValueError(kind)
def expand(z,cfg):
    return tuple(cfg[i]+np.arange(z.shape[j])/cfg[i+1] for j,i in enumerate([3,5,7]))
def mesh(t,y,x,z,e):
    assert np.isfinite(z).all() and abs(z).max()<5
    if not np.allclose(np.diff(t),np.diff(t)[0],atol=1.e-5):
        from scipy.interpolate import interp1d
        assert np.all(np.isin(np.diff(t),[.125,.25]))
        regular=np.arange(t[0],t[-1]+.0001,.125)
        assert np.allclose(np.setdiff1d(regular,t)*24,[60,201,372])
        z=interp1d(t,z,axis=0)(regular)
        t=regular
    # HYCOM's latitude step changes beyond 40 S. Interpolate to a regular grid there.
    specs=[]
    for u in (t,y,x):
        step=np.diff(u)
        assert step.min()>0
        specs.append((u[0],(len(u)-1)/(u[-1]-u[0])))
    assert np.allclose(np.diff(t),np.diff(t)[0],atol=1.e-5)
    for axis,v in [(1,y),(2,x)]:
        step=np.median(np.diff(v))
        nominal=np.linspace(v[0],v[-1],len(v))
        if np.max(abs(nominal-v))<.0005:continue
        from scipy.interpolate import interp1d
        regular=np.linspace(v[0],v[-1],int(np.ceil((v[-1]-v[0])/np.round(np.diff(v).min(),3)))+1)
        z=interp1d(v,z,axis=axis)(regular)
        specs[axis]=(v[0],1./np.diff(regular).mean())
    e.w=np.array([*z.shape[:3],*np.array(specs).ravel()],float)
    e.water=np.ascontiguousarray(np.rint(z/SCALE),dtype='i2')
    t,y,x=expand(e.water,e.w)
    a,b,c,d=e.extent
    e.extent=(max(x[0],a),max(y[0],b),min(x[-1],c),min(y[-1],d))
    e.start=max(e.start,t[0]-.5/e.w[4])
    e.end=min(e.end,t[-1]+.5/e.w[4])
    e.cfg[:9]=e.w;e.cfg[18:22]=e.extent
    return e
def engine(kind,jobs=5):
    if kind in ('march','first'):return Engine(kind,jobs=jobs)
    p=Engine('march',jobs=jobs)
    return mesh(*source(kind),p)
def check(kind,e):
    # Compare velocities against a separate interpolation of the unrounded input.
    x0,y0=np.array(list(named().values())[:3]).T
    t=np.arange(0,16)
    p=params(x0[None,:],y0[None,:],t[:,None],'current')
    z=e.velocity(p)
    rng=np.random.default_rng(1874)
    x,y,day=rng.uniform(84,102,2200),rng.uniform(-42,-28,2200),rng.uniform(1,20,2200)
    samples=params(x,y,day,'current')
    T,Y,X,V=source(kind)
    b=RegularGridInterpolator((T,Y,X),V)
    test=b(np.stack([day,y,x],axis=-1))
    delta=np.abs(e.velocity(samples)-test)
    print('check',kind,np.mean(delta),delta.max(),'fixed point mean',z.reshape(-1,3,2).mean(0).round(3).tolist(),flush=True)
    assert delta.mean()<.0008 and delta.max()<.05
    return dict(field=kind,max_abs_ms=delta.max(),mean_abs_ms=delta.mean(),nt=len(T),ny=len(Y),nx=len(X),begin=T[0],end=T[-1])
def campaign(kinds,n=COUNT,jobs=5):
    t=time.perf_counter()
    for field in kinds:
        e=engine(field,jobs=jobs)
        v=check(field,e)
        pd.DataFrame([v]).to_csv(ROOT/f'check_{field}.csv',index=False,float_format='%.8f')
        rows=[]
        for j,(name,(x,y)) in enumerate(named().items()):
            for m in list(FLOWS)[:4]:
                seed=27012+127*j
                z=run(e,np.full(n,x),np.full(n,y),m,K=250,seed=seed)
                d=arrivals(z,n,True).iloc[0].to_dict()
                rows.append(dict(site=name,lon=x,lat=y,field=field,K=250,n=n,model=m,seed=seed,
                            mean_x=z[:,0].mean(),mean_y=z[:,1].mean(),**d))
            if j<3:print(field,name,np.array([[r[k] for k in ('f1','f2','f3','f4')] for r in rows[-4:-1]]).sum(0),flush=True)
        pd.DataFrame(rows).to_csv(ROOT/f'named_{field}.csv',index=False,float_format='%.7f')
        print('complete',field,round(time.perf_counter()-t,3),flush=True)
if __name__=='__main__':campaign(sys.argv[1:])
