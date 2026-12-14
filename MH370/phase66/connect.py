"""Construct smooth-in-velocity examples to test, not infer, a route to A1.
Geodesic terminal leg, linear-ramp vertical velocities and an earlier constant heading-rate turn.
"""
from critical import *
def terminal(d,kt=500.,avg=13800.,warm=(0.,0.),err=(0.,0.),offset=0.,ramp=15.):
    # Integrate backwards along a geodesic. BFO determines vertical rates, not positions.
    x=d.x.to_numpy();y=d.y.to_numpy()
    b=azimuth(x,y,S)+offset
    speed=kt*co.KTS
    h1=np.full_like(x,H);h2=h1-.4
    for _ in range(10):
        travel=h2*1000/(avg*FPM)
        x1,y1,b1=G.fwd(x,y,b,speed*(travel+co.DURATION))
        x2,y2,b2=G.fwd(x,y,b,speed*travel)
        def fall(t,lon,lat,alt,b0,hz,bias):
            u,v=co.uv(kt,b0)
            row=sat.link(t,lon,lat,alt,u,v,details=True)
            vz=(row[1]+bias-hz)/row[7]
            check=sat.link(t,lon,lat,alt,u,v,vz=-vz)[1]+bias
            assert np.max(abs(check-hz))<1.e-7
            return row[0],vz
        bt1,v1=fall(T1,x1,y1,h1,b1,182.,warm[0]+err[0])
        bt2,v2=fall(T2,x2,y2,h2,b2,-2.,warm[1]+err[1])
        h1=H-v1*ramp/2000
        h2=h1-(v1+v2)*co.DURATION/2000
    assert np.max(abs(travel*avg*FPM-h2*1000))<1.e-6
    assert (v1>0.).all() and (v2>v1).all() and (h2>0).all()
    v3=(h2*1000-v2*ramp*.5)/(travel-ramp*.5)
    assert np.min(v3)>0 and np.all(travel>ramp)
    x3,y3,_=G.fwd(x1,y1,b1,(travel+co.DURATION)*speed)
    assert np.max(G.inv(x3,y3,x,y)[2])<1.e-4
    k1=abs(bt1-18400)/62
    k2=abs(bt2-18380)/43
    k3=abs(bt2-18410)/43
    return pd.DataFrame(dict(i=d.i,j=d.j,x=x,y=y,kt=kt,avg=avg,x1=x1,y1=y1,b1=b1%360,h1=h1,bt1=bt1,v1=v1/FPM,
                   x2=x2,y2=y2,b2=b2%360,h2=h2,bt2=bt2,v2=v2/FPM,v3=v3/FPM,secs=travel,
                   bfo_error1=err[0],bfo_error2=err[1],w1=warm[0],w2=warm[1],s1=k1,s2=k2,
                   primary=np.maximum(k1,k2),strict=np.maximum.reduce([k1,k2,k3]),ramp=ramp)).reset_index(drop=True)
def reverse(q,turn,v0,dur,n):
    # Forward extra rotation is turn, measured relative to parallel transport.
    x=q.x1.to_numpy();y=q.y1.to_numpy();a=q.b1.to_numpy()
    dt=dur/n
    v=q.kt.to_numpy()
    for j in range(n):
        k=v+(v0-v)*((j+.5)/n)
        x,y,a=G.fwd(x,y,a+180.-turn/(2*n),dt*co.KTS*k)
        a=a-turn/(2*n)
    x,y,a=G.fwd(x,y,a+180.,np.broadcast_to((T1-T-dur)*co.KTS*v0,v.shape))
    bt,bf=sat.link(T,x,y,H,*co.uv(v0,a))
    return x,y,a%360,bt-18040.,bf-252.
def match(q,v0=500.,duration=120.,side=1.,n=18,bt=0.):
    # Look for a crossing of the time-11 range. Bisection need not find every crossing.
    lo=np.zeros(len(q));hi=lo+180
    def test(a):return reverse(q,a*side,v0,duration,n)[3]-bt
    valid=(test(lo)>=0.)&(test(hi)<=0.)
    for _ in range(25):
        a=(hi+lo)*.5
        left=test(a)>=0.
        lo[left]=a[left];hi[~left]=a[~left]
    a*=side
    x,y,az,dt,df=reverse(q,a,v0,duration,240)
    z=q.copy()
    z['v0']=v0;z['duration']=duration;z['side']=side;z['bracket']=valid
    z['x11']=x;z['y11']=y;z['az11']=az;z['extra_turn']=a
    z['dt11']=dt;z['df11']=df
    z['score11']=np.maximum(abs(dt)/29,abs(df)/7)
    z['score']=np.maximum(z.score11,z.primary)
    z['score_both']=np.maximum(z.score11,z.strict)
    return z
def run():
    d=data()
    rows=[]
    for name,rate,err in [('floor',13800.,0.),('milder',11500.,0.),('slow',10000.,0.),('lower',13800.,-28.)]:
        q=terminal(d,avg=rate,err=(err,err))
        for side in [1.,-1.]:
            a=match(q,side=side);a['name']=name;rows.append(a)
    t=pd.concat(rows,ignore_index=True)
    t.to_csv(P66/'construct.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    rows=[]
    for (name,side),a in t.groupby(['name','side']):
        valid=a.bracket&(a.az11>=150)&(a.az11<=210)
        rows.append(dict(name=name,side=side,n=len(a),bracket=a.bracket.sum(),south=valid.sum(),az=a.az11.median(),
                 angle=a.extra_turn.median(),bt=a.dt11.abs().max(),bf=a.df11.median(),min=a.score.min(),max=a.score.max(),
                 ok1=(a.score<=1).sum(),ok2=(a.score<=2).sum(),s1=(valid&(a.score<=1)).sum(),s2=(valid&(a.score<=2)).sum(),
                 both1=(valid&(a.score_both<=1)).sum(),both2=(valid&(a.score_both<=2)).sum()))
    r=pd.DataFrame(rows);r.to_csv(P66/'joined.csv',index=False,float_format='%.7f')
    print(r.round(3).to_string(index=False))
    print(t[(t.side==1)&(t.name=='floor')].iloc[[0]].T.round(3).to_string())
if __name__=='__main__':run()
