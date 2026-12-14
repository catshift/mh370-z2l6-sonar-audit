"""Use the local profile to stress-test the near-zero entry of Table 1.
All angles and distances are WGS84. No ice, slope, reflection or raypath model.
"""
from seawater import *
STATIONS=list(product([0.,-.05,.05],repeat=2))
def weak():
    p=published().query("tag=='k3902_26824'").iloc[0]
    rows=[]
    for dx,dy in STATIONS:
        site=(SITE[0]+dx,SITE[1]+dy)
        for ft in FTS:
            @lru_cache(None)
            def values(angle):
                b=p.bearing+angle
                d,s,x=cross(b,ft,site)
                a=path(b,d,site=site)
                return dict(axis=d*(1/a.axis).mean(),z1000=d*(1/a.z1000).mean(),constant=d/1500.,
                             fastest=d*(1/a.fastest).mean(),s=s,lon=x,dist=d)
            for c in ('axis','z1000','constant','fastest'):
                for time in (5.,0.,-5.,-(T2-T0),-60.):
                    f=lambda t:p.t-T0+time-values(t)[c]
                    assert f(-2)<0
                    r=brentq(f,-2.,16.,xtol=.000005)
                    q=values(r)
                    rows.append(dict(ft=ft,dx=dx,dy=dy,model=c,later_obs=time,angle_delta=r,
                                     deg=r+p.bearing,source_s=q['s'],source_lon=q['lon'],c=q['dist']/q[c],
                                     residual=f(r),delta0=f(0),delta1=f(1),delta3=f(3)))
            values.cache_clear()
        print('profile',dx,dy,flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'critical.csv',index=False,float_format='%.7f')
    print(a.residual.abs().max())
    print(a.query('model=="axis"').groupby('later_obs').angle_delta.agg(['min','median','max']))
def terminals():
    a=pd.read_csv(ROOT.parent/'phase8/continuations.csv.gz')
    p=published().query('source=="Table1"')
    out=[]
    for dx,dy in STATIONS:
        site=(SITE[0]+dx,SITE[1]+dy)
        b,dist=bearing(a.lon.values,-a.south.values,site)
        for low,high in [(1486.,1500.),(1430.,1570.)]:
            early=T2+a.seconds2.values+dist/high
            late=T2+a.seconds2.values+dist/low
            for h in p.itertuples():
                err=np.maximum.reduce([early-h.t,h.t-late,np.zeros(len(a))])
                diff=abs((b-h.bearing+180)%360-180)
                for tol in [1.,3.]:
                    idx=np.flatnonzero(diff<=tol)
                    if not len(idx): continue
                    i=idx[np.argmin(err[idx])]
                    out.append(dict(tag=h.tag,dx=dx,dy=dy,low=low,high=high,tol=tol,near5=(err[idx]<=5.).sum(),
                                    near30=(err[idx]<=30.).sum(),i=i,site=a.site.iloc[i],elapsed=T2-T0+a.seconds2.iloc[i],
                                    degdiff=diff[i],residual=err[i]))
    r=pd.DataFrame(out)
    r.to_csv(ROOT/'corners.csv',index=False,float_format='%.6f')
    print(r.groupby(['low','tol']).residual.min(),flush=True)
if __name__=='__main__':terminals();weak()
