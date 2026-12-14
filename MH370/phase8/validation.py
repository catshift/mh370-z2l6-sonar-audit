"""Validate trajectory interpolation, ground/air distinction, mode logic and step convergence."""
from propagate import *
from scipy.interpolate import RegularGridInterpolator
def chk():
    rng=np.random.default_rng(123378)
    n=2000
    t=rng.uniform(1320.,22790.,n);fl=rng.uniform(200.,407.,n);x=rng.uniform(80,108,n);y=rng.uniform(-42.,10.,n)
    mode=rng.integers(0,5,n);az=rng.uniform(150.,220.,n);mach=rng.uniform(.55,.85,n)
    z=toframe(run(t,x,y,[leg(t,az,mach,fl,mode)])[:,0])
    assert not z.flag.any()
    wx=np.load(CACHE/'era8.npz')
    vals={}
    for k,name in [('u','east'),('v','north'),('t','K'),('z','km')]:
        interp=RegularGridInterpolator((wx['hours'],np.log(wx['p']),wx['y'],wx['x']),wx[k])
        ref=interp(np.column_stack([t/3600,np.log(pressure(fl)),y,x]))
        if k=='z':ref=ref/9.80665/(1-ref/9.80665/6371000)/1000
        vals[k+'_max']=float(abs(z[name]-ref).max())
        assert vals[k+'_max']<1e-7
    assert abs(z.mach-mach).max()<1.e-12
    assert abs(z.gs-np.hypot(z.u,z.v)).max()<1.e-10
    assert abs(z.tas-np.hypot(z.u-z.east,z.v-z.north)).max()<1.e-10
    assert abs(np.where(np.isin(mode,[1,3]),z.heading,z.track)-az-np.where(np.isin(mode,[2,3]),z.declination,0)).max()<1.e-9
    # Constant ground-speed geodesic with a non-trivial course. Height changes the distance on the ellipsoid.
    a=run(2000.,97.,7.,[leg(22400.,189.4,-452.,350.,'geodesic')],step=15.)[0,0]
    az1,az2,d=GEOD.inv(97.,7.,a[0],a[1])
    assert abs((az1%360)-189.4)<.0004
    assert abs((az2+180)%360-a[2])<.0004
    assert d<20400*452*KTS
    vals.update(geod_az1=az1%360,geod_az2=(az2+180)%360,geod_end=a[2],surface_dist=d/1e3,
                flight_dist=a[13],samples=n)
    print(vals)
    (ROOT/'integration_tests.json').write_text(json.dumps(vals,indent=2))
def repeat():
    rng=np.random.default_rng(114035)
    n=500
    t=3200.;last=22769.416
    x=rng.uniform(92.,95.,n);y=rng.uniform(3.,6.,n)
    az=rng.uniform(171.,191.,n);mode=np.arange(n)%5
    fl=rng.uniform(300.,397.,n);m=rng.uniform(.72,.84,n)
    def solve(step):
        a=run(t,x,y,[leg(last,az,m,fl,mode)],step)[:,0]
        b=run(last,a[:,0],a[:,1],[leg(t,a[:,2],m,fl,mode)],step)[:,0]
        return a,b
    ref,_=solve(4.)
    rows=[]
    for dt in [240.,160.,120.,90.,60.,45.,30.,15.]:
        a,b=solve(dt)
        inside=(a[:,15]+b[:,15]+ref[:,15])==0
        d=GEOD.inv(ref[:,0],ref[:,1],a[:,0],a[:,1])[2]
        r=GEOD.inv(x,y,b[:,0],b[:,1])[2]
        for j,k in enumerate(MODES):
            mask=inside&(mode==j)
            rows.append(dict(mode=k,step=dt,n=mask.sum(),median=np.median(d[mask]),p95=np.percentile(d[mask],95),
                             worst=d[mask].max(),roundtrip=np.median(r[mask]),roundtrip_max=r[mask].max()))
    q=pd.DataFrame(rows)
    print(q.groupby('step')[['median','p95','worst','roundtrip','roundtrip_max']].max().round(3).to_string())
    q.to_csv(ROOT/'step_test.csv',index=False,float_format='%.6g')
def demonstration():
    rows=[]
    x=93.7;y=0;t=6062.906;last=22769.416
    for mode in MODES:
        a=run(t,x,y,[leg(t,180,mode=mode),leg(last,mode=mode)],step=45)[0]
        q=toframe(a);q['mode']=mode;q['seconds']=[t,last];rows.append(q)
    pd.concat(rows).to_csv(ROOT/'course_demo.csv',index=False,float_format='%.7f')
if __name__=='__main__':chk();repeat();demonstration()
