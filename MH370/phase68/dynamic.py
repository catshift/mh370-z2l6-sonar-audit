"""Inverse construction with variable speed, continuous direction/velocity and exact ground displacement."""
from air import *
from dataclasses import dataclass,replace
@dataclass(frozen=True)
class Test:
    config:str='first'
    h0:float=12192.
    # Earth-relative horizontal speed over WGS84 in m/s; fixed-time knots around T1 and T2.
    start:float=225.
    v15:float=203.
    shape0:float=0.
    v50:float=195.
    v90:float=204.
    v1:float=216.
    v2:float=214.
    peak:float=247.
    shape:float=0.
    final:float=150.
    glide:float=22.
    rise:float=15.
    recover:float=20.
    target:float=18393.
    bearing:float=0.
    w1:float=0.
    w2:float=0.
    bias1:float=0.
    bias2:float=0.
def pre_speed(t,z):
    b=np.interp(t,[-120.,-105.,-70.,-30.,0.],[z.start,z.v15,z.v50,z.v90,z.v1])
    u=np.clip((t+120.)/15.,0.,1.)
    return b+(z.v15-z.start)*z.shape0*u*(1.-u)
def movevec(x,y,a,d):
    p=np.broadcast_arrays(x,y,a,d)
    values=G.fwd(*[np.ascontiguousarray(s.ravel()) for s in p])
    return [np.asarray(v).reshape(p[0].shape) for v in values]
def sinkrate(t,x,y,h,heading,speed,corr,obs):
    u,v=co.uv(speed/co.KTS,heading)
    data=sat.link(t,x,y,h*.001,u,v,details=True)
    w=(data[1]+corr-obs)/data[7]
    assert np.max(abs(sat.link(t,x,y,h*.001,u,v,vz=-w)[1]+corr-obs))<1.e-7
    return data[0],w
def ending(d,z):
    x=d.x.to_numpy();y=d.y.to_numpy()
    a=azimuth(x,y,S)+z.bearing
    # Iterate time-2 distance, range and vertical rates jointly.
    r2=np.full_like(x,60000.)
    h1=np.full_like(x,z.h0-2200.)
    h2=h1-450.
    d12=co.DURATION*(z.v1+z.v2)*.5
    for _ in range(10):
        x1,y1,b1=movevec(x,y,a,r2+d12)
        x2,y2,b2=movevec(x,y,a,r2)
        q1,w1=sinkrate(T1,x1,y1,h1,b1,z.v1,z.w1+z.bias1,182.)
        q2,w2=sinkrate(T2,x2,y2,h2,b2,z.v2,z.w2+z.bias2,-2.)
        r2-=(q2-z.target)*sat.C/2000/.775
        h1=z.h0-(120-z.rise)*z.glide-z.rise*.5*w1
        h2=h1-.5*(w1+w2)*co.DURATION
    assert np.max(abs(q2-z.target))<.000001
    cv=z.recover
    rise=((z.v2+z.peak)*.5+z.shape*(z.peak-z.v2)/6)*cv
    t_fall=cv+(r2-rise)*2/(z.peak+z.final)
    w3=(h2-.5*w2*cv)/(t_fall-.5*cv)
    assert np.min(t_fall)>cv and np.min(w3)>0
    return dict(x=x,y=y,course=a,x1=x1,y1=y1,a1=b1%360,h1=h1,bt1=q1,w1=w1,x2=x2,y2=y2,a2=b2%360,
                h2=h2,bt2=q2,w2=w2,range_m=r2,fall=t_fall,w3=w3,mean_fpm=h2/t_fall/FPM)
def preleg(e,z,turn,n,collect=False):
    x,y,b=e['x1'],e['y1'],e['a1']
    times=np.linspace(-120.,0.,n+1)
    sp=pre_speed(times,z)
    mid=pre_speed(.5*(times[1:]+times[:-1]),z)
    if collect:hist=[(x,y,b)]
    for j in range(n):
        speed=(sp[n-j]+4*mid[n-1-j]+sp[n-1-j])/6
        x,y,b=movevec(x,y,b+180-turn/(2*n),120*speed/n)
        b-=turn/(2*n)
        if collect:hist.append((x,y,b))
    if collect:return times,sp,[np.stack(a) for a in zip(*hist[::-1])]
    x,y,b=movevec(x,y,b+180.,(T1-T-120.)*z.start)
    r,q=sat.link(T,x,y,z.h0*.001,*co.uv(z.start/co.KTS,b))
    return dict(x11=x,y11=y,a11=b%360,dt11=r-18040,df11=q-252)
def join(d,z,n=120):
    e=ending(d,z)
    lo=np.zeros(len(d));hi=lo+180
    def f(angle):return preleg(e,z,angle,24)['dt11']
    valid=(f(lo)>0.)&(f(hi)<0.)
    for _ in range(24):
        ang=.5*(lo+hi)
        a=f(ang)>0.
        lo[a]=ang[a];hi[~a]=ang[~a]
    q=preleg(e,z,ang,n)
    t=pd.DataFrame(dict(**e,**q,turn=ang,bracket=valid))
    t['score']=np.maximum.reduce([abs(t.bt2-18380)/43,abs(t.bt1-18400)/62,abs(t.dt11)/29,abs(t.df11)/7])
    t['both']=np.maximum(t.score,abs(t.bt2-18410)/43)
    t['id']=d.index
    return t
def path(a,z,step=1.):
    n=round(120/step)
    q={k:a[k].to_numpy() for k in a.columns}
    u,pre,(x0,y0,b0)=preleg(q,z,q['turn'],n,True)
    def repeat(t):return np.broadcast_to(t[:,None],x0.shape)
    t=repeat(u);v=repeat(pre)
    ramp=z.rise
    w=np.minimum(1.,(t+120)/ramp)*z.glide+np.maximum(0,(t+ramp)/ramp)*(q['w1']-z.glide)
    h=z.h0-np.vstack([np.zeros(len(a)),np.cumsum(.5*(w[:-1]+w[1:])*np.diff(t,axis=0),axis=0)])
    assert np.max(abs(h[-1]-q['h1']))<1.e-5
    # Each new leg has exactly integrated fore-aft and vertical displacement.
    t_all=[t];v_all=[v];w_all=[w];h_all=[h];pos=[(x0,y0,b0)]
    remain=q['range_m']+.5*(z.v1+z.v2)*co.DURATION
    for dur,endv,endw,shape in [(co.DURATION,z.v2,q['w2'],0.),(z.recover,z.peak,q['w3'],z.shape),(q['fall']-z.recover,z.final,q['w3'],0.)]:
        s=np.linspace(0.,1.,int(np.ceil(np.max(dur)/step))+1)[1:,None]
        elapsed=s*dur
        vs=v_all[-1][-1];ws=w_all[-1][-1]
        v0=vs+(endv-vs)*s*(1.+shape*(1.-s));w0=ws+(endw-ws)*s
        vavg=vs+(endv-vs)*s*(.5+shape*(.5-s/3.))
        rem=remain-vavg*elapsed
        xx,yy,bb=movevec(q['x'],q['y'],q['course'],rem)
        remain=rem[-1]
        t_all.append(t_all[-1][-1]+elapsed)
        h_all.append(h_all[-1][-1]-(ws+w0)*.5*elapsed)
        w_all.append(w0);v_all.append(v0)
        pos.append((xx,yy,bb))
    x,y,b=[np.vstack(k) for k in zip(*pos)]
    t,v,w,h=[np.vstack(k) for k in [t_all,v_all,w_all,h_all]]
    assert np.max(abs(h[-1]))<.00001 and np.max(abs(remain))<.00001
    assert np.max(G.inv(x[-1],y[-1],q['x'],q['y'])[2])<1.e-4
    return t,x,y,b%360,v,h,w
if __name__=='__main__':
    d=data().iloc[::36]
    z=Test()
    a=join(d,z);k=path(a,z)
    print(a[['h1','bt1','w1','h2','w2','w3','fall','mean_fpm','a11','turn','score']].agg(['min','max']).round(2).to_string())
    print(k[0].shape)
