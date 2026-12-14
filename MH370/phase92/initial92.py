"""Export the state and one-sided aerodynamic force *before* the last emission."""
from pathlib import Path
import sys
P92=Path(__file__).resolve().parent
sys.path.insert(0,str(P92.parent/'phase90'))
from end90 import *
def extract(dt):
    d=pd.read_csv(P92.parent/'phase91'/'end.csv').query('ref==3 and idx==72')
    # Use the known incoming curve, including its curvature. Discard every point after T2.
    t,x,y,b,v,h,w=[a[:,0] for a in history(d,*site(),step=dt)]
    ix=np.where(t<=co.DURATION+1.e-8)[0][-4:]
    t,x,y,b,v,h,w=[p[ix] for p in (t,x,y,b,v,h,w)]
    assert abs(t[-1]-co.DURATION)<1.e-7
    assert abs(x[-1]-d.x2.iloc[0])<1.e-8 and abs(v[-1]-d.s2.iloc[0])<1.e-7
    _,_,e,n,up=sat.frame(x,y,0.)
    N,M=scales67(y)
    vel=(((1+h/N)*v*np.sin(sat.R*b))[:,None]*e+((1+h/M)*v*np.cos(sat.R*b))[:,None]*n-w[:,None]*up)
    acc=(11*vel[-1]-18*vel[-2]+9*vel[-3]-2*vel[-4])/(6*(t[-1]-t[-2]))
    p=sample(T2,x,y,h)
    air=vel-e*p['east'][:,None]-n*p['north'][:,None]-up*p['up'][:,None]
    u=sat.unit(air)[-1];L=sat.unit(up[-1]-sat.dot(up[-1],u)*u);R=np.cross(u,L)
    s2=np.sin(y[-1]*sat.R)**2
    g=9.7803253359*(1+.00193185265*s2)/np.sqrt(1-sat.E*s2)-3.086e-6*h[-1]
    aero=acc+g*up[-1]+2*np.cross([0.,0.,OMEGA],vel[-1])
    F=.5*p['rho'][-1]*sat.dot(air[-1],air[-1])*WING/MASS
    CL=np.linalg.norm(np.cross(u,aero))/F
    CD=-sat.dot(aero,u)/F
    roll=np.arctan2(sat.dot(aero,R),sat.dot(aero,L))/sat.R
    return dict(step=dt,t=T2,x=x[-1],y=y[-1],h=h[-1],v=v[-1],b=b[-1],w=w[-1],
        vx=vel[-1,0],vy=vel[-1,1],vz=vel[-1,2],ax=acc[0],ay=acc[1],az=acc[2],cl=CL,cd=CD,roll=roll)
if __name__=='__main__':
    d=pd.DataFrame([extract(q) for q in (.2,.05,.02)])
    assert np.ptp(d[['cl','cd','roll']].values,axis=0).max()<1.e-5
    d.to_csv(P92/'initial.csv',index=False,float_format='%.14g')
    print(d.to_string(index=False))
