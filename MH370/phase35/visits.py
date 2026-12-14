"""Check chronology of ship fixes against map coloring, without publishing a copy of the track."""
from bounds import *
from tracks import raw
def run():
    d=common();b=boxes()
    u=pd.concat([raw(j) for j in (-1,-2,-3,-4)],ignore_index=True)
    assert len(u)==3182 and u.utc.is_monotonic_increasing
    periods=[('sc',u),('early',u[u.utc<pd.Timestamp('2018-01-29',tz='UTC')]),
             ('next',u[(u.utc>=pd.Timestamp('2018-01-29',tz='UTC'))&(u.utc<pd.Timestamp('2018-02-05',tz='UTC'))]),
             ('preDec',pd.concat([raw(j) for j in (1,2,3)],ignore_index=True)),('dec',raw(5))]
    results=[]
    for w in b.itertuples():
        for tag,ship in periods:
            lon,lat=ship.lon.to_numpy(),ship.lat.to_numpy()
            dd=m.WGS.inv(np.full(len(lon),w.centroid_lon),np.full(len(lon),w.centroid_lat),lon,lat)[2]/1000
            inside=(w.lon_min<=lon)&(lon<=w.lon_max)&(w.lat_min<=lat)&(lat<=w.lat_max)
            for lim in [6.5,100]:
                use=(ship.kts<=lim).to_numpy()
                j=np.argmin(np.where(use,dd,np.inf))
                near=ship.iloc[j];q=use&inside
                results.append(dict(id=w.id,era=tag,lim=lim,available=use.sum(),in_box=q.sum(),km_10=(use&(dd<10)).sum(),
                    km_5=(use&(dd<5)).sum(),nearest_km=dd[j],time=near.utc,speed=near.kts))
    a=pd.DataFrame(results)
    a.to_csv(HERE/'visits.csv',index=False,float_format='%.7f')
    print(a.query("id in ['A2','A3','C1'] and era in ['sc','early','next'] and lim==100").to_string(index=False))
if __name__=='__main__':run()
