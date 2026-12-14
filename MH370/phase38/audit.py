"""Offline cross-check UTC solar position and older SGP4 implementation at the four frame centers."""
from viewpoint import *
sys.path.insert(0,str(HERE/'.cache'/'astronomy'))
import ephem
def run():
    assert ephem.__version__=='4.2.1'
    rows=[];z=pd.read_csv(HERE/'bounds.csv')
    for tag,s,u,v in records():
        if tag not in ['20140331','20140402']:continue
        satellite=ephem.readtle("PLEIADES 1A",u,v)
        for i,(x,y) in scenes().items():
            obs=ephem.Observer();obs.lat=str(y);obs.lon=str(x);obs.elevation=0;obs.pressure=0
            for lim in [25,30,47]:
                r=z[(z.tle==int(tag))&(z.scene==i)&(z.limit==lim)].iloc[0]
                sec=[(pd.Timestamp(t)-pd.Timestamp(T0)).total_seconds() for t in [r.start,r.end]]
                for n,t in enumerate(np.linspace(*sec,61)):
                    ts=T0+dt.timedelta(seconds=float(t))
                    g=geometry(t,s,x,y)
                    obs.date=ephem.Date(ts)
                    sun=ephem.Sun(obs)
                    az=np.degrees(float(sun.az));el=np.degrees(float(sun.alt))
                    sa=sky(az,90-el)
                    sat=sky(g['az'],g['zen'])
                    vec=sat[:2]/sat[2]-sa[:2]/sa[2]
                    apparent=np.degrees(np.arctan2(*vec))%360
                    satellite.compute(obs)
                    independent=sky(np.degrees(float(satellite.az)),90-np.degrees(float(satellite.alt)))
                    rows.append(dict(tle=tag,scene=i,limit=lim,n=n,time=g['time'],sun=az,el=el,shadow=az+180,app=apparent,
                                     diff_az=az-g['sun'],diff_el=el-g['elevation'],diff_app=apparent-g['apparent_shadow'],
                                     orbit_angle=np.degrees(np.arccos(np.clip(sat@independent,-1,1))),
                                     range_diff_km=float(satellite.range)/1000-g['range_km']))
    q=pd.DataFrame(rows);q.to_csv(HERE/'audit.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    print(q[['diff_az','diff_el','diff_app','orbit_angle','range_diff_km']].abs().max())
    print(q[q.limit==47].shadow.describe().round(4))
    print(q[q.scene==4].groupby('limit').app.agg(['min','max']).round(3))
if __name__=='__main__':run()
