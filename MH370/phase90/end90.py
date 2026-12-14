"""Continuous horizontal and vertical velocities from TARGET. An inverse kinematic construction, not an airworthiness model."""
from entry90 import *
def to_state(a,xc,yc):
    # Quadratic in lon/lat. True speeds and courses below come from WGS84 derivatives,
    # not the dummy progression coordinate D*u.
    x=a.x0.to_numpy();y=a.y0.to_numpy()
    az=a.a0.to_numpy()*sat.R
    dx=xc-x;dy=yc-y
    D=G.inv(*[w.copy() for w in np.broadcast_arrays(x,y,xc,yc)])[2]
    N,M=scales67(y)
    bx=D*np.sin(az)/(np.cos(y*sat.R)*N*sat.R)
    by=D*np.cos(az)/(M*sat.R)
    def ground(d,v):
        q=d/D
        xx=x+dx*q+(bx-dx)*q*(1-q)
        yy=y+dy*q+(by-dy)*q*(1-q)
        n,m=scales67(yy)
        east=(bx+2*(dx-bx)*q)*v/D*n*sat.R*np.cos(yy*sat.R)
        north=(by+2*(dy-by)*q)*v/D*m*sat.R
        return xx,yy,np.rad2deg(np.arctan2(east,north))%360,np.hypot(east,north)
    return D,ground
def conditions(a,xc,yc):
    D,ground=to_state(a,xc,yc)
    initial=a.v0.to_numpy()
    dv,mid,v1,v2,v3,v4=[a[k].to_numpy() for k in ['dv','drop','v1','v2','v3','v4']]
    v15=initial-dv
    t1=BEFORE;t2=co.DURATION
    d1=(initial+v15)*7.5+(v15+v1)*.5*(t1-15.)
    d2=d1+.5*(v1+v2)*t2
    x1,y1,b1,s1=ground(d1,v1)
    x2,y2,b2,s2=ground(d2,v2)
    h0=a.h0.to_numpy()
    h1=h0-(t1-7.5)*mid
    h2=h1-400.
    for _ in range(6):
        bt1,w1=sinkrate(T1,x1,y1,h1,b1,s1,a.c1.to_numpy(),182.)
        bt2,w2=sinkrate(T2,x2,y2,h2,b2,s2,a.c2.to_numpy(),-2.)
        h1=h0-(t1-15.)*mid-7.5*w1
        h2=h1-t2*.5*(w1+w2)
    delay=a.delay.values
    tf=delay+(D-d2-.5*delay*(v2+v3))*2/(v3+v4)
    w3=(h2-w2*delay*.5)/np.maximum(1.,tf-.5*delay)
    b=a.copy()
    for k,p in dict(D=D,v15=v15,h1=h1,h2=h2,bt1=bt1,bt2=bt2,w1=w1,w2=w2,w3=w3,tf=tf,
                b1=b1,b2=b2,x1=x1,y1=y1,x2=x2,y2=y2,s1=s1,s2=s2).items():b[k]=p
    b['primary']=np.maximum(abs(bt1-18400.)/62,abs(bt2-18380.)/43)
    b['both']=np.maximum(b.primary,abs(bt2-18410.)/43)
    b['fpm']=h2/tf/co.SCALE
    b['valid']=(tf>delay+1.)&(w3>0)&(h2>0)&(w1>0)
    return b
def history(a,xc,yc,step=1.):
    # Piecewise linear speed and sink. The midpoint for horizontal pre-deceleration
    # is evaluated explicitly at the start of the final 15 s vertical ramp.
    D,ground=to_state(a,xc,yc)
    n=len(a);zeros=np.zeros(n);one=np.ones(n)
    p={k:v.to_numpy() for k,v in a.items()}
    t=BEFORE
    vpre=p['v1']+(p['v15']-p['v1'])*15/(t-15)
    times=[15*one,(t-30.)*one,15*one,one*co.DURATION,p['delay'],p['tf']-p['delay']]
    vs=[p['v0'],p['v15'],vpre,p['v1'],p['v2'],p['v3'],p['v4']]
    ws=[zeros,p['drop'],p['drop'],p['w1'],p['w2'],p['w3'],p['w3']]
    t0=-t*one;d0=zeros;h0=p['h0'];rows=[]
    for j,dt in enumerate(times):
        assert dt.min()>0
        f=np.linspace(0,1,1+int(np.ceil(dt.max()/step)))[int(j>0):,None]
        u=dt*f;v=vs[j]+(vs[j+1]-vs[j])*f
        w=ws[j]+(ws[j+1]-ws[j])*f
        d=d0+.5*(vs[j]+v)*u
        h=h0-.5*(ws[j]+w)*u
        tm=t0+u
        rows.append([tm,*ground(d,v),h,w])
        t0=tm[-1];d0=d[-1];h0=h[-1]
        if j in (2,3):
            assert abs(h0-p['h'+str(j-1)]).max()<.0001
    assert abs(d0-D).max()<.0001 and abs(h0).max()<.0001
    r=[np.vstack(m) for m in zip(*rows)]
    assert abs(r[3][0]-p['a0']).max()<.00001 and abs(r[4][0]-p['v0']).max()<.0001
    assert abs(r[1][-1]-xc).max()<1e-7 and abs(r[2][-1]-yc).max()<1e-7
    return r
def evaluate(a,xc,yc,step=2.):
    hist=history(a,xc,yc,step)
    k=loads(hist,subsonic=False)
    b=a.copy()
    for name in ['n','short','older','cd','cas','drag','mach','cl','q']:
        b[name+'_min']=np.min(k[name],0);b[name+'_max']=np.max(k[name],0)
    b['vmax_kt']=np.max(hist[4],axis=0)/co.KTS
    b['turn_deg']=np.sum(abs(np.diff(np.unwrap(hist[3],period=360,axis=0),axis=0)),axis=0)
    b['passive']=b.drag_min>=0
    b['clean']=b.short_min>=0
    b['diagnostic']=(b.cas_max<=330)&(b.n_max<=1.3)&(b.mach_max<=.89)&(b.vmax_kt<=500.)
    return b
def example(ids=[7161,6021,6024,5514]):
    z=pd.read_csv(P/'entries.csv.gz').set_index('tid').loc[ids].reset_index()
    x,y=site()
    a=z.assign(dv=14,drop=[23.,42.,35.,20.],v1=175.,v2=172.,v3=161.,v4=120.,delay=18.,c1=0.,c2=0.)
    b=conditions(a,x,y)
    t=evaluate(b,x,y,.25)
    print(t[['tid','D','w1','w2','w3','h1','tf','bt1','bt2','both','short_min','short_max','cd_max','n_max','cl_max','cas_max','mach_max','turn_deg']].round(4).to_string(index=False))
if __name__=='__main__':example()
