"""Prepare interpolation grids for March 2014, including a separate test of the 2010 WMM coefficients."""
from sat import *
from signals import CACHE
import sys,hashlib
from scipy.ndimage import map_coordinates
sys.path.insert(0,str(CACHE/'pkg'))
DATE=2014+(65+21./24)/365
def model():
    from pygeomag import GeoMag
    return GeoMag(coefficients_file='wmm/WMM_2010.COF')
def wmm():
    g=model()
    # Declination only from Table 5 of the WMM2010 report. Rounded to 0.01 degree.
    expected=[-6.13,.97,70.21,-6.57,.94,69.62,-5.21,.88,70.04,-5.63,.86,69.45]
    rows=[]
    for time in (2010.,2012.5):
        for alt in [0,100]:
            for lat,lon in [(80,0),(0,120),(-80,240)]:
                data=g.calculate(glat=lat,glon=lon,alt=alt,time=time)
                ref=expected[len(rows)]
                rows.append(dict(year=time,km=alt,y=lat,x=lon,D=data.d,reference=ref,error=data.d-ref))
    q=pd.DataFrame(rows)
    print('test',q.error.abs().max(),flush=True)
    assert q.error.abs().max()<.0051
    q.to_csv(ROOT/'wmm_checks.csv',index=False,float_format='%.7f')
    x=np.arange(74.,116.1,.5);y=np.arange(14.,-47.1,-.5)
    grids=[]
    for year,h in [(DATE,11.),(DATE,0.),(2010.,11.)]:
        z=np.array([[g.calculate(glat=float(v),glon=float(u),alt=h,time=year).d for u in x] for v in y])
        grids.append(z)
    z=np.stack(grids)
    print('variation fields',np.percentile(z[0],[0,50,100]),np.abs(z[1:]-z[0]).max(axis=(1,2)),flush=True)
    rng=np.random.default_rng(478)
    l=rng.uniform(74,116,1000);b=rng.uniform(-47,14,1000)
    direct=np.array([g.calculate(glat=float(v),glon=float(u),alt=11.,time=DATE).d for u,v in zip(l,b)])
    delta=map_coordinates(z[0],[(14-b)*2,(l-74)*2],order=1)-direct
    stats=dict(samples=len(delta),median_abs=np.median(abs(delta)),maximum_abs=np.max(abs(delta)),
               rms=np.sqrt(np.mean(delta**2)),height_max=np.max(abs(z[1]-z[0])),time_max=np.max(abs(z[2]-z[0])),
               date=DATE,sha256=hashlib.sha256(z.tobytes()).hexdigest())
    assert stats['maximum_abs']<.01
    (ROOT/'wmm_grid.json').write_text(json.dumps(stats,indent=2))
    print(stats)
    np.savez_compressed(CACHE/'wmm.npz',x=x,y=y,d=z)
def pressure(fl):
    # Flight level in hundreds of feet treated as ISA geopotential height.
    h=np.array(fl)*30.48
    T0=288.15;g=9.80665;R=287.05287;k=.0065;T=T0-11000*k
    return 1013.25*np.power(1-k*np.minimum(h,11000)/T0,g/(k*R))*np.exp(-g*np.maximum(0,h-11000)/(R*T))
def pack():
    a=np.load(CACHE/'era8.npz')
    assert np.all(a['hours']==np.arange(-1,8)) and np.all(a['x']==np.linspace(74,116,169)) and np.all(a['y']==np.linspace(14,-47,245))
    assert np.all(a['p']==[150,175,200,225,250,300,350,400,450,500,600,700,850,925,1000])
    q=pd.read_csv(ROOT/'era_sources.csv')
    data=[]
    for key in ('u','v','t','z'):
        b=a[key]
        for v,h in zip(b,a['hours']):
            row=q.loc[(q['key']==key)&(q.rel_hour==h)].iloc[0]
            assert hashlib.sha256(v.tobytes()).hexdigest()==row.sha256_le_float32
        data.append(b)
    m=np.ascontiguousarray(np.stack(data,axis=-1))
    assert m.shape==(9,15,245,169,4) and np.isfinite(m).all()
    np.save(CACHE/'wx.npy',m)
if __name__=='__main__':pack();wmm()
