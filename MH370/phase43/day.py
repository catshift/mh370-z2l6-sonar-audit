"""Global Fishing Watch v3 data (CC BY-NC 4.0). Never interpret a missing fishing record as empty water."""
from subset import *
from pyproj import Geod
G=Geod(ellps='WGS84')
RADII=[1,2,5,10,22]
def entry(day,z):
    if day.year==2014:return z.read(key(day))
    return check(offsets(day.year)[key(day)][0],(C/(key(day)+'.deflate')).read_bytes())
def sites():
    pos=pd.read_csv(HERE.parent/'phase18'/'positives.csv').query("inner==3")
    for i,(k,t) in enumerate(zip(['pos2','pos6','main'],pos.itertuples())):
        day=pd.Timestamp(t.id.split('_')[1][1:])
        yield k,day,t.x,t.y
        yield k+'_prior',day,t.guess_x,t.guess_y
    phr=pd.read_csv(HERE.parent/'phase37'/'plates.csv')
    for k,p in phr.groupby('scene'):
        yield 'PHR'+str(k),pd.Timestamp('2014-03-23'),p.x.mean(),p.y.mean()
def km(lon,lat,x,y):
    return np.array(G.inv(*[np.ascontiguousarray(z) for z in np.broadcast_arrays(np.asarray(lon,dtype=float),lat,x,y)])[2])/1000
def near(d,x,y):
    # Minimum over all grid centres. Tighten spatial prefilter only after checking an outside bound.
    p=d[(abs(d.x-x)<=10)&(abs(d.y-y)<=10)]
    if len(p)==0 or np.min(np.hypot((p.x-x)*np.cos(np.deg2rad(y)),p.y-y))>=6:p=d
    rr=km(p.x,p.y,x,y)
    i=rr.argmin()
    r=p.iloc[i]
    # distance to any point in a .01 deg square differs by < 0.80 km from its centre
    ans=dict(km=rr[i],lower=max(0,rr[i]-.8),upper=rr[i]+.8,flag=r.flag,gear=r.geartype,
             hours=r.hours,fishing=r.fishing_hours,grid_x=r.x,grid_y=r.y)
    for h in RADII+[50,100,250]:
        b=p.loc[rr<=h]
        ans.update({f'n{h}':len(b),f'h{h}':b.hours.sum(),f'f{h}':b.fishing_hours.sum()})
    return ans
def small(day,z):
    path=C/(str(day.date())+'.pkl')
    if path.exists():return pd.read_pickle(path)
    raw=entry(day,z)
    d=pd.read_csv(io.BytesIO(raw))
    assert (d.date==str(day.date())).all()
    d['x']=d.cell_ll_lon+.005;d['y']=d.cell_ll_lat+.005
    assert len(d)>0
    # Check the 10-degree bound for these tropical/peri-tropical sites again on each query.
    t=d[d.x.between(72,122)&(d.y.between(-8,30)|d.y.between(-46,-24))].copy()
    t.attrs.update(nworld=len(d),sha256=hashlib.sha256(raw).hexdigest())
    t.to_pickle(path)
    return t
def process(z,day):
    d=small(day,z)
    out=[]
    for name,ref,x,y in sites():
        if name!='main' and abs((day-ref.replace(year=day.year)).days)>1:continue
        if name not in ['main','main_prior'] and day.year!=2014:continue
        dist=near(d,x,y)
        if dist['km']>600:
            q=pd.read_csv(io.BytesIO(entry(day,z)))
            q['x']=q.cell_ll_lon+.005;q['y']=q.cell_ll_lat+.005
            dist=near(q,x,y)
        out.append(dict(site=name,when=day,offset=(day-ref).days,x=x,y=y,**d.attrs,**dist))
    return out
def main(fast):
    ds=list(pd.date_range('2014-01-01','2014-12-31'))+days(2013)+days(2015)
    special=[pd.Timestamp('2014-03-'+i) for i in ['07','06','08','02','03','01','05','23','22','24']]
    ds=special if fast else special+sorted(set(ds)-set(special))
    with load('2014') as z,ThreadPoolExecutor(4) as pool:
        rows=[]
        for i,r in enumerate(pool.map(lambda day:process(z,day),ds)):
            rows+=r
            if i%50==0:print(i,ds[i].date(),r[0]['site'],round(r[0]['km'],2),flush=True)
    p=pd.DataFrame(rows)
    p.to_csv((C if fast else HERE)/'days.csv',index=False,float_format='%.8f')
    print(p[p.offset==0][['site','when','km','flag','gear','n22','h22','n100']].round({'km':3,'h22':3}).to_string(index=False))
    m=p[(p.site=='main')&(p.when.dt.year==2014)]
    if not fast:print('annual counts',[(k,int((m.km<=k).sum())) for k in RADII+[50,100]],m.km.describe())
if __name__=='__main__':main('fast' in sys.argv)
