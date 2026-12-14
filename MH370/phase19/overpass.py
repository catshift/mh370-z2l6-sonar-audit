"""Intersect each saved aircraft trajectory with the SNPP scan plane and project to sea level.
Use detector epoch only to set one common sub-scan constant. Keep all aircraft parameters frozen.
"""
from replay import *
from hashlib import sha256
sys.path.insert(0,str(HERE.parent/'phase18'))
import orbit as o
date=o.EPOCH[7]
t0=3337.18
sat=min(o.elements(),key=lambda r:abs(r[0]-o.ordinal(date)))[1]
def exact(t):
    return np.concatenate(o.coord(date+o.dt.timedelta(seconds=float(t)),sat))
DT=np.arange(-120.,121.,10.)
coef=np.polynomial.polynomial.polyfit(DT,np.stack([exact(i) for i in DT]),7)
def rv(t):
    return np.polynomial.polynomial.polyval(t,coef)
def check():
    grid=np.linspace(-95.,95.,41)
    err=np.linalg.norm(np.stack([exact(x) for x in grid]).T-rv(grid),axis=0)
    assert err.max()<2.e-5  # 2 cm, includes the one-double Julian date rounding in GST
    print('Max polynomial error',err.max())
def cart(x,y,h):
    return np.array(o.G2C.transform(x,y,h*1000.))*.001
def plane(a,t):
    b=rv(t)
    return ((a-b[:3])*b[3:]).sum(axis=0)
ZERO=plane(o.ecef(*o.L0,0.),0.)
def next_dt(a,t):
    # Newton step for a fixed terrestrial point. The slower aircraft velocity is accounted for by iteration.
    f=plane(a,t)-ZERO
    return t-f/(plane(a,t+.5)-plane(a,t-.5))
def scan(x,y):
    a=cart(*np.broadcast_arrays(x,y,0.))
    v=np.zeros_like(a[0])
    for _ in range(4): v=next_dt(a,v)
    return v
def project(a,t):
    # Intersect extension of satellite-to-aircraft line with Earth, WGS84, altitude zero.
    b=rv(t)[:3]
    u=a-b
    radius=np.array([G.a,G.a,G.b])[:,None]*.001
    v=a/radius
    w=u/radius
    k=(w*w).sum(axis=0)
    l=(v*w).sum(axis=0)
    m=(v*v).sum(axis=0)-1.
    g=a-u*(l+np.sqrt(l*l-k*m))/k
    x,y,h=o.C2G.transform(*(g*1000))
    assert np.max(np.abs(h))<.001
    return x,y
def projection(hold):
    q=data(hold)
    parts=[]
    for key,a in q.groupby(KEYS,sort=False):
        h=model(*key)
        S,M,p=unpack(a,h)
        b,r,_,_,us=cr.calc(S,M,h,p,detail=True)
        assert np.max(abs(b.score.to_numpy()-a.score.to_numpy()))<.0001
        P=dict(zip(h.limits()[0],p.T))
        dt=np.zeros(len(a))
        for j in range(6):
            assert (abs(dt)<95.).all(),(dt.min(),dt.max())
            z=query(h,M,P,r,t=t0+dt,start1941=us[:,0])
            if j==0: start=z.copy()
            u=cart(z[:,0],z[:,1],z[:,9])
            dt1=next_dt(u,dt)
            if j!=5: dt=dt1
        assert np.max(abs(dt-dt1))<.0001
        assert not z[:,15].any()
        x,y=project(u,dt)
        k=a[['case','hold','phase','family','stamp','mode','fl','slow','score','south','lon','delay0019','boundary']].copy()
        k['dt'],k['air_x'],k['air_y'],k['air_h'],k['px'],k['py']=dt,z[:,0],z[:,1],z[:,9],x,y
        k['dist']=geod(x,y,*o.L0)
        k['init_x'],k['init_y']=start[:,0],start[:,1]
        parts.append(k)
    q=pd.concat(parts).sort_index()
    ray=pd.read_csv(CACHE/f'ray_{hold}.csv.gz',low_memory=False).set_index('case').loc[q.case]
    err=geod(q.init_x,q.init_y,ray.old_x55,ray.old_y55)
    assert err.max()<1.e-5
    q['simple_km']=ray.old_miss.to_numpy()
    q['shift']=geod(q.px,q.py,ray.old_px,ray.old_py)
    q.drop(columns=['init_x','init_y'],inplace=True)
    csv(q,f'overpass_{hold}.csv.gz','%.10g')
    print(hold,'epoch range',q.dt.min(),q.dt.max(),'max shift',q['shift'].max(),flush=True)
    return q
def samples(a):
    reg=pd.read_csv(o.HOME/'regional.csv').query('threshold>.7').copy()
    rows=[]
    for r in reg.itertuples():
        rows.append(dict(source='peak',component=r.component,x=r.x,y=r.y,peak=r.peak))
        if r.component==5:
            rows.append(dict(source='sheet',component=r.component,x=o.L0[0],y=o.L0[1],peak=r.peak))
        if r.second>r.bg:
            # Sensitivity only, not an assumption that the two samples came from a point source.
            w=(r.second-r.bg)/(r.peak+r.second-2*r.bg)
            rows.append(dict(source='pair',component=r.component,x=r.x+w*(r.x2-r.x),y=r.y+w*(r.y2-r.y),peak=r.peak))
    out=[]
    for (hold,phase),u in a.groupby(['hold','phase']):
        for r in rows:
            d=geod(u.px,u.py,r['x'],r['y'])
            for fam in ['any','base','angle1','both1']:
                f=(u.family==fam).to_numpy() if fam!='any' else np.ones(len(u),bool)
                for cap in [6,10,20,np.inf]:
                    cond=(u.score.to_numpy()<=cap)&f
                    if not cond.any(): continue
                    i=np.argmin(np.where(cond,d,np.inf))
                    best=u.iloc[i]
                    count={f'n_{j}km':np.sum(cond&(d<=j)) for j in [1,2,5,10,22,50]}
                    out.append(dict(**r,hold=hold,phase=phase,pool=fam,cap=cap,count=cond.sum(),**count,
                        case=best.case,family=best.family,south=best.south,lon=best.lon,score=best.score,
                        dist_km=d[i],delay0019=best.delay0019,second=best['dt'],mode=best['mode']))
    z=pd.DataFrame(out)
    csv(z,'pre_hits.csv.gz')
    print(z.query("source=='peak' and phase=='normal' and hold=='last' and pool=='any' and cap==10")
          [['component','case','south','dist_km','score','n_1km','n_5km']].round(3).to_string(index=False))
    print(z.query("source=='sheet' and phase=='normal' and pool=='any'")
          [['hold','cap','count','case','dist_km','score','n_1km','n_2km','n_5km','n_22km']].round(3).to_string(index=False))
if __name__=='__main__':
    check()
    if 'tables' not in sys.argv:
        for i in ['all','last']:projection(i)
    a=pd.concat([pd.read_csv(HERE/f'overpass_{i}.csv.gz') for i in ['all','last']])
    samples(a)
