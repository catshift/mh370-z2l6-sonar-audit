"""Reanalysis continuation from 450 hPa to the sea surface."""
from surface import P68,C68,SFC
from met67 import *
@lru_cache()
def full():
    a=dict(np.load(C68/'surface.npz'))
    d=pd.read_csv(P68/'sources.csv')
    for k in SFC+['omega']:
        for t,b in enumerate(a[k],6):
            s=d[(d.key==('w' if k=='omega' else k))&(d.rel_hour==t)].iloc[0]
            assert hashlib.sha256(b.tobytes()).hexdigest()==s.sha256_le_float32
    w=sources()
    assert np.all(w['x']==a['x']) and np.all(w['y']==a['y'])
    x=a['x'];y=a['y']
    with np.load(P68.parent/'phase8'/'.cache'/'era8.npz') as u:
        i=np.searchsorted(u['x'],x);j=np.searchsorted(-u['y'],-y)
        v={k:u[k][-2:,:,j[0]:j[-1]+1,i[0]:i[-1]+1].astype(float) for k in ['u','v','z','t']}
        v['height']=v['z']/GRAV/(1.-v['z']/(GRAV*RE))
        v['lp']=np.broadcast_to(np.log(u['p'][None,:,None,None]*100),v['height'].shape)
    v['w']=np.concatenate([w['w'],a['omega']],axis=1)
    del v['z']
    for k,z in zip(['u','v','t','lp','height','w'],[a[SFC[0]],a[SFC[1]],a[SFC[2]],np.log(a[SFC[3]].astype('d')),a[SFC[3]]*0,a[SFC[3]]*0]):
        v[k]=np.concatenate([v[k],z[:,None,:,:]],axis=1)
    assert np.all(np.diff(v['height'],axis=1)<0)
    return {**v,'x':x,'y':y}
def sample(t,x,y,h):
    v=full()
    a,b,c,z=np.broadcast_arrays(t/3600-6,4*(x-v['x'][0]),4*(v['y'][0]-y),h)
    shape=a.shape
    hour,lon,lat,z=[p.ravel() for p in (a,b,c,z)]
    z=z.clip(0,None)
    def f(k,idx,i=lon,j=lat,time=hour):
        return map_coordinates(v[k],np.broadcast_arrays(time,idx,j,i),order=1,cval=np.nan)
    hi=np.full_like(z,15,dtype=int);lo=0*hi
    for _ in range(4):
        mid=(hi+lo)//2
        s=f('height',mid)>=z
        lo[s]=mid[s];hi[~s]=mid[~s]
    lo=np.minimum(lo,14);hi=lo+1
    h0=f('height',lo);h1=f('height',hi)
    assert (h0>=z-.0001).all() and (z>=h1-.0001).all()
    idx=lo+(z-h0)/(h1-h0)
    assert np.allclose(f('height',idx),z,atol=.0001)
    u,n,temp,omega,lp=[f(k,idx) for k in ('u','v','t','w','lp')]
    p=np.exp(lp)
    e,m=scales67(y.ravel())
    dx=(e+z)*np.cos(y.ravel()*sat.R)*sat.R/4
    dy=(m+z)*sat.R/4
    d=.04
    ax=(f('height',idx,i=lon+d)-f('height',idx,i=lon-d))/(2*d*dx)
    ay=(f('height',idx,j=lat-d)-f('height',idx,j=lat+d))/(2*d*dy)
    dt=(f('height',idx,time=1.)-f('height',idx,time=0.))/3600
    dp=(h1-h0)/(f('lp',hi)-f('lp',lo))/p
    wind=dt+ax*u+ay*n+dp*omega
    # The last bin uses surface winds instead of extrapolating the pressure winds below the ocean.
    r=dict(east=u,north=n,up=wind,temp=temp,pressure=p,rho=p/(287.053*temp))
    assert all(np.isfinite(q).all() for q in r.values())
    return {k:b.reshape(shape) for k,b in r.items()}
if __name__=='__main__':
    x=np.array([89.,90.,88.]);y=np.array([-37.,-38.,-36.])
    for h in [7500,12000]:
        a=sample(T1,x,y,h);b=weather(T1,x,y,h)
        for k in ['east','north','up','temp']:assert np.allclose(a[k],b[k],atol=.000001)
    print(sample(T1,x,y,0.))
