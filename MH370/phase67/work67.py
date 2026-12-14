"""Specific work of all non-gravitational forces in the local air frame (J/kg).
Zero-drag and high-L/D cases are tests of stated kinematics, not flight dynamics.
"""
from met67 import *
def curved(q,n=120):
    # Uniform turn, integrated backwards. At a marker the ground track is continuous.
    turn=q.extra_turn.to_numpy()
    assert (q.duration==120).all()
    end=q.kt.to_numpy();start=q.v0.to_numpy()
    x=q.x1.to_numpy();y=q.y1.to_numpy();az=q.b1.to_numpy()
    t=np.r_[np.linspace(-120.,0.,n+1),np.linspace(0.,co.DURATION,max(3,n//15+1))[1:]]
    xs=[x];ys=[y];bs=[az]
    for k in range(n):
        kt=end+(start-end)*((k+.5)/n)
        x,y,az=G.fwd(x,y,az+180.-turn/(2*n),kt*co.KTS*(120/n))
        az=az-turn/(2*n)
        xs.append(x);ys.append(y);bs.append(az)
    xs=xs[::-1];ys=ys[::-1];bs=bs[::-1]
    for value in t[n+1:]:
        x,y,az=G.fwd(xs[n],ys[n],bs[n],end*co.KTS*value)
        xs.append(x);ys.append(y);bs.append(az+180.)
    x,y,b=[np.stack(v) for v in (xs,ys,bs)]
    v0=q.v1.to_numpy()*FPM;v1=q.v2.to_numpy()*FPM;ramp=q.ramp.to_numpy()
    time=t[:,None]
    h=H*1000-v0*.5/ramp*np.clip(time+ramp,0,ramp)**2
    s=np.clip(time,0,None)
    h-=s*v0+.5*(v1-v0)*s*s/co.DURATION
    sink=v0*np.clip(1.+time/ramp,0,1)+(v1-v0)*s/co.DURATION
    kt=end+(start-end)*np.maximum(0.,-time/120.)
    assert np.max(abs(q.h1.to_numpy()*1000-h[n]))<.0001
    assert np.max(abs(q.h2.to_numpy()*1000-h[-1]))<.0001
    return t,x,y,b,kt,h,sink
def avg(a):return .5*(a[:-1]+a[1:])
def energy(kine,windscale=1.,height_shift=0.,time_shift=0.,vertical='up'):
    t,x,y,b,kt,h,sink=kine
    # Radius corrections distinguish ellipsoid distance and speed at altitude.
    N,M=scales67(y)
    wx=weather(T1+t[:,None]+time_shift,x,y,h+height_shift)
    _,_,east,north,up=sat.frame(x,y,0.)
    def vec(u,v,z):return u[...,None]*east+v[...,None]*north+z[...,None]*up
    vel=vec((1.+h/N)*kt*co.KTS*np.sin(b*sat.R),(1.+h/M)*kt*co.KTS*np.cos(b*sat.R),-sink)
    wind=windscale*vec(wx['east'],wx['north'],wx[vertical])
    air=vel-wind
    tas=np.linalg.norm(air,axis=2)
    mach=tas/np.sqrt(1.4*287.053*wx['temp'])
    # Normal gravity minus a linear free-air correction. The vertical is geodetic.
    s2=np.sin(sat.R*y)**2
    gravity=9.7803253359*(1+.00193185265*s2)/np.sqrt(1.-sat.E*s2)-3.086e-6*h
    gravity_vec=gravity[...,None]*up
    rotation=2*np.cross(np.array([0.,0.,OMEGA]),vel)
    dt=np.diff(t)[:,None,None]
    dv=np.diff(vel,axis=0)
    # Integrated specific force and work with the interval midpoint air-relative velocity.
    impulse=dv+dt*avg(gravity_vec+rotation)
    force=np.linalg.norm(impulse,axis=-1)
    drag25=force*np.linalg.norm(avg(air),axis=-1)/np.sqrt(1+25**2)
    work=sat.dot(impulse,avg(air))
    calm=sat.dot(impulse,avg(vel))
    # Compare against a telescoping form in the ground frame.
    kinetic=.5*np.diff(sat.dot(vel,vel),axis=0)
    geo=avg(gravity)*np.diff(h,axis=0)
    coriolis=sat.dot(avg(rotation),avg(vel))*dt[:,:,0]
    assert np.max(abs(coriolis))<1.e-6
    check=calm-(kinetic+geo)
    u=sat.unit(avg(up))
    vertical_impulse=abs(sat.dot(impulse,u))
    horiz=np.linalg.norm(np.cross(impulse,u),axis=-1)
    def cumulative(v):return np.vstack([np.zeros((1,v.shape[1])),np.cumsum(v,axis=0)])
    r=dict(h=h,wind_e=wx['east'],wind_n=wx['north'],wind_z=wx[vertical],tas=tas,mach=mach,
        work=cumulative(work),calm=cumulative(calm),check=cumulative(check),horizontal=cumulative(horiz),
        vertical=cumulative(vertical_impulse),ld25=cumulative(work+drag25))
    return r
def compress(q,kine,v,save=False):
    t,x,y,b,kt,h,sink=kine
    first=np.searchsorted(t,0.)
    overview=q[['i','j','x','y','name','side','score','score_both','extra_turn']].copy().reset_index(drop=True)
    overview['wind_e']=v['wind_e'][0]
    overview['wind_n']=v['wind_n'][0]
    overview['max_w']=abs(v['wind_z']).max(axis=0)
    overview['mach0']=v['mach'][0]
    overview['peak_ma']=v['mach'].max(axis=0)
    overview['peak_level_ma']=v['mach'][:np.searchsorted(t,-15.)+1].max(axis=0)
    overview['closure']=abs(v['check']).max(axis=0)
    # Pre-specified windows plus two local diagnostics.
    for name,index in [('30',np.searchsorted(t,-90.)),('60',np.searchsorted(t,-60.)),('105',np.searchsorted(t,-15.)),('120',first),('128',-1)]:
        for key in ['work','calm','horizontal','vertical','ld25']:
            overview[key+'_'+name]=v[key][index]
    for window in [30,60]:
        width=round(window/(t[1]-t[0]))
        def section(key):
            w=v[key][:first+1];return w[width:]-w[:-width]
        work=section('work');sh=section('horizontal');sv=section('vertical')
        best=work.argmax(axis=0)
        overview['win'+str(window)]=work.max(axis=0)
        overview['start'+str(window)]=t[best]
        for e,z in [(2.,.2),(5.,.5),(10.,1.)]:
            overview['stress%d_%d'%(window,e)]=(work-e*sh-z*sv).max(axis=0)
        overview['drag%d'%window]=section('ld25').max(axis=0)
    return overview
def group(d):
    keys=['wind_e','wind_n','max_w','mach0','peak_ma','closure','work_30','work_60','work_105','calm_105','work_120','work_128',
        'ld25_105','win30','win60','stress30_2','stress30_5','stress30_10','stress60_2','stress60_5','stress60_10']
    parts=[]
    for (name,side),a in d.groupby(['name','side']):
        for scale in [0,1,2]:
            b=a if not scale else a[a.score<=scale]
            if b.empty:continue
            for k in keys:
                s=b[k]
                parts.append(dict(name=name,side=side,scale=scale,variable=k,n=len(s),min=s.min(),median=s.median(),max=s.max(),positive=(s>0).sum()))
    return pd.DataFrame(parts)
def read():
    return pd.read_csv(P67.parent/'phase66'/'construct.csv.gz')
def run():
    d=read();output=[]
    for (name,side),q in d.groupby(['name','side']):
        k=curved(q);s=energy(k)
        output.append(compress(q,k,s))
        print(name,side,flush=True)
    v=pd.concat(output,ignore_index=True)
    v.to_csv(P67/'energy.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    p=group(v)
    p.to_csv(P67/'summary.csv',index=False,float_format='%.8f')
    print(p.query("name=='floor' and side==1 and scale==2").round(3).to_string(index=False))
if __name__=='__main__':run()
