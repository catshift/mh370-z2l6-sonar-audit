"""Required total aerodynamic force per unit mass with engines off, inferred from kinematics."""
from dynamic import *
MASS=174369.
WING=427.8
def avg(a):return (a[:-1]+a[1:])*.5
def loads(kine,shift=0,wind=1.,subsonic=True):
    t,x,y,b,v,h,sink=kine
    N,M=scales67(y)
    wx=sample(T1+t+shift,x,y,h)
    _,_,e,n,up=sat.frame(x,y,0.)
    def vec(a,l,k):return a[...,None]*e+l[...,None]*n+k[...,None]*up
    vel=vec((1.+h/N)*v*np.sin(b*sat.R),(1.+h/M)*v*np.cos(b*sat.R),-sink)
    airmotion=wind*vec(wx['east'],wx['north'],wx['up'])
    tas=avg(vel-airmotion)
    speed=np.linalg.norm(tas,axis=-1)
    mach=speed/np.sqrt(1.4*287.053*avg(wx['temp']))
    s2=np.sin(sat.R*y)**2
    gravity=9.7803253359*(1+.00193185265*s2)/np.sqrt(1.-sat.E*s2)-3.086e-6*h
    dt=np.diff(t,axis=0)
    acc=np.diff(vel,axis=0)/dt[:,:,None]+avg(gravity[...,None]*up+2*np.cross(np.array([0.,0.,OMEGA]),vel))
    drag=-sat.dot(acc,tas)/speed
    lift=np.linalg.norm(np.cross(acc,tas),axis=-1)/speed
    dynamic=.5*avg(wx['rho'])*speed**2
    cd=drag*MASS/(dynamic*WING)
    cl=lift*MASS/(dynamic*WING)
    clean=.024+.047*cl**2
    alt=.034+.051*cl**2
    norm=lift/GRAV
    # Compressible subsonic calibrated airspeed; diagnostic only.
    qc=avg(wx['pressure'])*((1+.2*mach**2)**3.5-1)
    cas=340.294*np.sqrt(5*((1+qc/101325.)**(2/7)-1))/co.KTS
    if subsonic:assert np.max(mach)<1.
    else:cas=np.where(mach<1.,cas,np.inf)
    return dict(dt=dt,utc=T1+avg(t),time=avg(t),lon=avg(x),lat=avg(y),heading=avg(np.unwrap(b,period=360,axis=0))%360,
          h=avg(h),sink=avg(sink),u=avg(wx['east']),v=avg(wx['north']),w=avg(wx['up']),p=avg(wx['pressure']),
          tas=speed,gs=avg(v),mach=mach,cas=cas,q=dynamic,drag=drag,lift=lift,n=norm,cl=cl,cd=cd,
          clean=clean,short=cd-clean,older=cd-alt,work=-speed*drag*dt,ld25=drag-lift/25)
def table(a,k):
    z=a.copy()
    for key in ['mach','cas','n','cl','cd','drag','q','short','older','ld25','work']:
        z[key+'_low']=k[key].min(0);z[key+'_high']=k[key].max(0)
    z['passive']=(k['drag']>=0).all(0)
    z['drag25']=(k['ld25']>=0).all(0)
    z['polar']=(k['short']>=0).all(0)
    z['ok']=z.bracket&(z.both<=1)&z.a11.between(150.,210.)
    z['ma']=z.mach_high<=.89;z['speed']=z.cas_high<=330
    z['J_kg']=k['work'].sum(0)
    return z
def intervals(k):
    stages=[-120,-105,-70,-30,-15,0,co.DURATION,co.DURATION+20,60.,120.,220.,500.]
    rows=[]
    for lo,hi in zip(stages,stages[1:]):
        m=(k['time']>=lo)&(k['time']<hi)
        if not m.any():continue
        a=dict(start=lo,end=hi)
        for key in ['cd','cl','n','drag','ld25','short','older','mach','cas','work']:
            p=k[key][m]
            a[key+'_min']=p.min();a[key+'_max']=p.max()
        rows.append(a)
    return pd.DataFrame(rows)
def inspect(z=Test(),d=None):
    if d is None:d=data().iloc[::17]
    a=join(d,z);k=loads(path(a,z))
    cols=['start','cd_min','cd_max','cl_max','n_max','ld25_min','short_min','older_min','mach_max','cas_max','work_max']
    print(intervals(k)[cols].round(4).to_string(index=False))
    return table(a,k),k
if __name__=='__main__':inspect()
