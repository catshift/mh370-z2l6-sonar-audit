"""Cross-implementation checks, using scipy rather than the compiled interpolation code."""
from engine import *
from scipy.ndimage import map_coordinates
def velocities(m,p):
    x,y,t=p[:,:3].T
    def read(q,fields):
        ijk=[(t-q[3])*q[4],(y-q[5])*q[6],(x-q[7])*q[8]]
        return np.array([map_coordinates(f,ijk,output='d',order=1,mode='nearest') for f in fields.transpose(3,0,1,2)])
    cur=read(m.w,m.water)*3.051851e-4
    wa=read(m.a,m.wave)
    amb=(cur[0]+cur[1]*1j)*p[:,3]
    swell=(wa[0]+wa[1]*1j)*.0005
    wind=(wa[2]+wa[3]*1j)*.1
    vv=amb+wind*(p[:,4]+p[:,5]*1j)+swell*(p[:,8]+p[:,9]*1j)+(p[:,6]+p[:,7]*1j)*wind/np.maximum(.01,abs(wind))
    return np.c_[vv.real,vv.imag]
def compare(a):
    rng=np.random.default_rng(8314)
    n=2500
    p=params(rng.uniform(29,119.9,n),rng.uniform(-50,-3.2,n),rng.uniform(0,a.end,n),'current')
    p[:,3:10]=np.array(list(models.values()))[rng.integers(len(models),size=n)]
    err=abs(velocities(a,p)-a.velocity(p)).max()
    assert err<1e-10
    x=params(rng.uniform(60,100,n),rng.uniform(-43,-15,n),rng.uniform(1.5,a.end-8,n),'extra20',capture=-1)
    x[:,3:10]=p[:,3:10]
    h=.25
    u=x.copy()
    def scale(z,y):
        d=z*h*86400/111195
        d[:,0]/=np.cos(np.deg2rad(y))
        return d
    for _ in range(12):
        step=scale(velocities(a,x),x[:,1])
        mid=x.copy();mid[:,:2]+=.5*step;mid[:,2]+=.5*h
        x[:,:2]+=scale(velocities(a,mid),mid[:,1]);x[:,2]+=h
    e,tr=a.positions(u,3,h=h,stride=2)
    err3=abs(e[:,:3]-x[:,:3]).max()
    assert err3<2.e-9 and np.array_equal(tr[-1],e[:,:2].astype('f'))
    # Whole-ensemble identity across CPU thread counts and across independent smaller jobs.
    u[:,10]=300;u[:,11]=.2
    b,z=a.positions(u,3,stride=1,seed=234,jobs=1)
    b2,z2=a.positions(u,3,stride=1,seed=234,jobs=6)
    b3,_=a.positions(u[:550],3,seed=234,jobs=2)
    assert np.array_equal(b,b2) and np.array_equal(z,z2,equal_nan=True) and np.array_equal(b[:550],b3)
    # Preserve the same diffusion increments when restarting a subset after one day.
    mid,_=a.positions(u,1,seed=234)
    ok=(mid[:,3]==0)&(mid[:,4]==0)
    v=u[ok].copy();v[:,:3]=mid[ok,:3]
    b4,_=a.positions(v,2,seed=234,skip=4)
    assert np.array_equal(b4,b[ok])
    # With advection off, each initial coordinate should have diffusion std sqrt(2 K dt).
    rw=params(np.full(80000,85.),-25.,0.,'static',300.)
    z,_=a.positions(rw,1)
    dx=(z[:,0]-85)*np.cos(np.deg2rad(-25));dy=z[:,1]+25
    z=np.stack([dx,dy])*111195/np.sqrt(2*300*86400)
    assert max(abs(z.mean(axis=1)))<.015 and max(abs(z.std(axis=1)-1))<.015
    assert abs(np.corrcoef(z)[0,1])<.02
    # Both ends of the first four lines are in water. A missing mid-step test would skip these islands.
    lines=np.array([[55.,-21.1,56.,-21.1],[57.,-20.22,58.,-20.22],[63.2,-19.71,63.6,-19.71],
            [39.55,-5.2,40.,-5.2],[90,-30,90.12,-30.1],[115,-30,115.1,-30.]])
    for k in (50,100,200):
        a.mask(k,0)
        codes,f=a.cross(lines).T
        assert codes.tolist()==[4,5,7,6,0,2],codes
        assert min(f)>0 and max(f[:4])<1
    a.mask()
    z,_=a.positions(params([55.5,115.,121.,28.,38.],[-21.1,-30.,-27.,-32.,-2.],0,'static'),2)
    assert z[:,3].tolist()==[4,2,-2,-1,-4]
    # Monotonic interpolation and fractional start times at model join.
    if a.phase=='full':
        q=params([82.,92.],[-36.,-30.],[511.,511.],'wave20')
        assert np.max(np.abs(velocities(a,q)-a.velocity(q)))<1e-10
    return dict(phase=a.phase,n=n,vel_max_ms=err,step3day_max_deg=err3,thread_exact=True,split_exact=True,
                cross_islands=4,coast_resolutions=3,walk_n=len(rw),walk_std_x=dx.std()*111195,walk_std_y=dy.std()*111195,
                expected_std_m=np.sqrt(2*300*86400))
if __name__=='__main__':
    q=compare(Engine(sys.argv[1] if len(sys.argv)>1 else 'pilot'))
    print(q)
    pd.DataFrame([q]).to_csv(HOME/('test_'+q['phase']+'.csv'),index=False)
