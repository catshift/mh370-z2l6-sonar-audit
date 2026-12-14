"""Bracketing ship reports. No connections between anonymous observations."""
from reports import *
from scipy.optimize import minimize_scalar
def interpolate(a):
    r=a[a.ship&(a.ii==1)&~a.anonymous&a.time.notna()].sort_values(['ident','time']).copy()
    result=[];way=[]
    for name,g in r.groupby('ident'):
        g=g.drop_duplicates(['time','lat','lon'])
        g=g[~g.duplicated('time',keep=False)]
        left=g[g.hours<=0]
        right=g[g.hours>0]
        if len(left)==0 or len(right)==0:continue
        p,q=left.iloc[-1],right.iloc[0]
        if min(p.km,q.km)>1800:continue
        az,_,m=G.inv(p.lon,p.lat,q.lon,q.lat)
        gap=q.time-p.time
        knots=m/1852/gap
        if gap>72.:continue
        def pos(t):
            return G.fwd(p.lon,p.lat,az,(t-p.hours)*m/gap)[:2]
        x,y=pos(0.)
        z=geod(X,Y,x,y)
        res=minimize_scalar(lambda t:geod(X,Y,*pos(t)),bounds=(p.hours,q.hours),method='bounded')
        result.append(dict(ident=name,earlier=p.row,later=q.row,start=p.hours,finish=q.hours,dt=gap,kt=knots,
            bearing=az%360,lon=x,lat=y,km=z,closest_h=res.x,closest_track_km=res.fun,
            from_km=p.km,to_km=q.km,ds0=p.ds,vs0=p.vs,ds1=q.ds,vs1=q.vs,
            min_peak_speed=max(max(0,p.km-8)/(-p.hours+.5),max(0,q.km-8)/(q.hours+.5))/1.852))
    b=pd.DataFrame(result).sort_values('km')
    save(b,'brackets.csv')
    print('bracketing reports',len(b))
    print(b[['ident','start','finish','dt','kt','lon','lat','km','closest_track_km','min_peak_speed']].head(9).round(2).to_string(index=False))
    u=a[(a.ship)&(a.km<=650)&(a.hours.abs()<=24)].copy()
    u['min_kt']=np.clip(u.km-8.,0.,None)/(u.hours.abs()+.5)/1.852
    u['could20']=u.min_kt<=20.
    u['could40']=u.min_kt<=40.
    save(u.sort_values('min_kt'),'reachable.csv')
    print('individual positions <=3h, <=6h, <=12h counts and speeds')
    for h in (3,6,12,24):
        q=u[u.hours.abs()<=h]
        print(h,len(q),q.min_kt.min(),q.could20.sum(),q.could40.sum())
    # Negative control for the straight-line interpolation, leave one report out within each track.
    rows=[]
    for name,g in r.groupby('ident'):
        g=g.drop_duplicates(['time','lat','lon'])
        g=g[~g.duplicated('time',keep=False)]
        for p,b,q in zip(g.itertuples(),g.iloc[1:].itertuples(),g.iloc[2:].itertuples()):
            if q.time-p.time>72:continue
            a1,_,d=G.inv(p.lon,p.lat,q.lon,q.lat)
            speed=d/1852/(q.time-p.time)
            if speed>40. or min(p.km,b.km,q.km)>900:continue
            x,y,_=G.fwd(p.lon,p.lat,a1,(b.time-p.time)/(q.time-p.time)*d)
            rows.append(dict(ident=name,row=b.row,interval=q.time-p.time,age=b.time-p.time,kt=speed,err=geod(b.lon,b.lat,x,y)))
    v=pd.DataFrame(rows)
    save(v,'track_checks.csv')
    print(v.groupby(pd.cut(v.interval,[0,6,12,24,48,72]),observed=True).err.agg(['size','median',lambda x:x.quantile(.9),'max']).round(3))
if __name__=='__main__':interpolate(pd.read_csv(D/'geographic.csv.gz',keep_default_na=False,na_values=['']))
