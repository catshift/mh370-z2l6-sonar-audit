"""Ignore mixed-in estimates, interpolate only navigation/ATC records. Do not trust a reversed course field."""
from positions import *
def pair(q,t):
    j=q.time.to_numpy().searchsorted(t,side='right')
    if not 1<=j<len(q):raise ValueError('outside track')
    r=q.iloc[j-1];d=q.iloc[j]
    az,_,m=G.inv(r.lon,r.lat,d.lon,d.lat)
    speed=m/(d.time-r.time)/KTS
    return r,d,az%360,speed
def between(q,t):
    r,d,az,v=pair(q,t)
    f=(t-r.time)/(d.time-r.time)
    x,y,_=G.fwd(r.lon,r.lat,az,v*KTS*(t-r.time))
    return x,y,((1-f)*r.alt+f*d.alt)/100.
def main():
    a=pd.read_csv(D/'positions.csv').query("kind=='log' and sample>0").set_index('flight')
    rows=[];valid=[]
    for key,typ,q in flights():
        if key not in a.index:continue
        r=a.loc[key]
        nav=q[q.anchor & q.alt.between(15000,43000)]
        z=q[q.time.between(BEGIN-300,END+300)]
        bad=peak=np.nan
        if len(z)>=2:
            u=z.iloc[:-1];v=z.iloc[1:]
            dist=o.geod(u.lon,u.lat,v.lon,v.lat)
            speeds=dist*1000/np.diff(z.time)/KTS
            bad=np.sum(speeds>750)
            peak=np.max(speeds)
        meta=dict(flight=key,model=typ,raw_jump_count=bad,raw_max_kt=peak)
        reason='not bracketed'
        if not nav.empty and nav.time.min()<=BEGIN and nav.time.max()>=END:
            pos=lambda t:between(nav,t)
            try:t=calctime(pos)
            except ValueError:t=None
            reason='no pass'
            if t is not None:
                b,c,az,gs=pair(nav,t)
                a1=location(pos,t)
                period=c.time-b.time
                reason='ok'
                if period>2000:reason='long gap'
                if gs<300 or gs>650:reason='speed'
                rev=abs((b.course-az+180.)%360-180.)
                meta.update(**a1,before=t-b.time,after=c.time-t,leg_s=period,kt=gs,az=az,from_type=b.type,to_type=c.type,
                    bearing_error=rev,archive_gap=o.geod(r.ground_x,r.ground_y,a1['ground_x'],a1['ground_y']))
                if reason=='ok':valid.append(dict(**meta,source='bracket'))
        rows.append(dict(**meta,status=reason))
    # Separate short extrapolation check. At most five minutes since an ADS-B record, recorded speed and track.
    raw=pd.read_csv(D/'positions.csv')
    for v in raw.query("kind=='project1' and sample>0 and sec-from_t<=300").itertuples():
        keep='flight model sec utc lon lat fl height ground_x ground_y parallax zenith to_sat'.split()
        valid.append(dict(**{k:getattr(v,k) for k in keep},source='extrap',before=v.sec-v.from_t,
                        kt=v.from_speed,az=v.from_course,from_type='FlightAware ADS-B',
                        archive_gap=o.geod(a.loc[v.flight,'ground_x'],a.loc[v.flight,'ground_y'],v.ground_x,v.ground_y)))
    q=pd.DataFrame(rows)
    q.to_csv(D/'audit.csv',index=False,float_format='%.9g')
    print(q[['flight','model','raw_jump_count','raw_max_kt','status','archive_gap','kt','az','bearing_error']].round(2).to_string(index=False))
    w=pd.DataFrame(valid)
    w.to_csv(D/'fixed.csv',index=False,float_format='%.10f')
    print(w[['flight','source','sec','before','after','lon','lat','ground_x','ground_y','parallax']].round(4).to_string(index=False))
if __name__=='__main__':main()
