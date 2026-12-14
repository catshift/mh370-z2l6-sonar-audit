"""Time-forward ECEF point mass in ERA5 with no specified destination or impact time."""
from pathlib import Path
import sys,itertools
import numpy as np
import pandas as pd
from pyproj import Geod
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase68'))
import force68 as f
sat=f.sat
g=Geod(ellps="WGS84")
A=pd.read_csv(P/'initial.csv').iloc[-1]
def design():
    a=pd.DataFrame(itertools.product([0,1],np.arange(5)*.02,[0,15,-15,30,-30],np.arange(4,23)*.025),
        columns=['older','extra','bank','cl'])
    a['case']=a.index
    return a
def field(t,s,ctrl,ramp=5.,law=None):
    # Location in geodetic coordinates, velocity and force in ECEF. Last two
    # variables integrate total work per unit mass and the air-relative part.
    x,y,h=s[:,:3].T
    v=s[:,3:6]
    N,M=f.scales67(y)
    _,_,e,n,up=sat.frame(x,y,0.)
    wx=f.sample(A.t+t,x,y,h)
    wind=wx['east'][:,None]*e+wx['north'][:,None]*n+wx['up'][:,None]*up
    air=v-wind;tas=np.linalg.norm(air,axis=1);u=air/tas[:,None]
    L=sat.unit(up-sat.dot(up,u)[:,None]*u)
    R=np.cross(u,L)
    older,extra,bank,cl=ctrl.T
    beta=.5*wx['rho']*tas*tas*f.WING/f.MASS
    if law is not None:
        cl=law(sat.dot(up,u),tas,beta,older,extra,bank,cl)
    w=np.minimum(1.,np.asarray(t)/ramp)
    w=w*w*(3-2*w)
    cl=A.cl+(cl-A.cl)*w
    polar=lambda c:.024+.010*older+(.047+.004*older)*c*c
    cd=polar(cl)+(1-w)*(A.cd-polar(A.cl))+w*extra
    roll=(A['roll']+(bank-A['roll'])*w)*sat.R
    lift=beta*cl
    force=lift[:,None]*(np.cos(roll)[:,None]*L+np.sin(roll)[:,None]*R)-(beta*cd)[:,None]*u
    s2=np.sin(y*sat.R)**2
    grav=9.7803253359*(1+.00193185265*s2)/np.sqrt(1.-sat.E*s2)-3.086e-6*h
    acc=force-grav[:,None]*up-2*np.cross([0.,0.,f.OMEGA],v)
    east=sat.dot(v,e)/(1+h/N);north=sat.dot(v,n)/(1+h/M)
    dh=sat.dot(v,up)
    dx=east/(N*np.cos(y*sat.R)*sat.R);dy=north/(M*sat.R)
    rate=np.column_stack([dx,dy,dh,acc,sat.dot(force,v)-grav*dh,-beta*cd*tas])
    mach=tas/np.sqrt(1.4*287.053*wx['temp'])
    qc=wx['pressure']*((1+.2*mach*mach)**3.5-1)
    cas=340.294*np.sqrt(5*((1+qc/101325.)**(2/7)-1))/f.co.KTS
    stats=dict(gs=np.hypot(east,north)/f.co.KTS,cas=cas,mach=mach,n=lift/f.GRAV,sink=-dh,tas=tas,
            bank=roll/sat.R,cl=cl,cd=cd,drag=beta*cd)
    return rate,stats
def simulate(a,dt=.5,limit=900.,keep=False,ramp=5.,rhs=field):
    n=len(a)
    controls=a[['older','extra','bank','cl']].to_numpy(float)
    s0=A[['x','y','h','vx','vy','vz']].to_numpy(float)
    states=np.tile(np.r_[s0,0.,0.],(n,1))
    done=np.zeros(n,bool)
    last=np.full(n,np.nan)
    maxk={};mink={};tracks=[]
    def record(ix,t,s,k,save):
        for key in ['cas','gs','mach','n','sink','tas','drag','cl','cd']:
            u=k[key]
            if key not in maxk:
                maxk[key]=np.full(n,-np.inf);mink[key]=np.full(n,np.inf)
            maxk[key][ix]=np.maximum(maxk[key][ix],u);mink[key][ix]=np.minimum(mink[key][ix],u)
        if keep and save:
            tracks.append(pd.DataFrame(dict(case=a['case'].values[ix],dt=t,x=s[:,0],y=s[:,1],h=s[:,2],**k)))
    for it in range(int(limit/dt)):
        ix=np.flatnonzero(~done)
        if len(ix)==0:break
        s=states[ix];c=controls[ix];t=it*dt
        k1,m=rhs(t,s,c,ramp)
        if it==0:assert np.max(abs(k1[:,3:6]-A[['ax','ay','az']].to_numpy(float)))<2.e-7
        record(ix,t,s,m,it%max(1,round(1./dt))==0)
        k2,_=rhs(t+.5*dt,s+dt*.5*k1,c,ramp)
        k3,_=rhs(t+.5*dt,s+dt*.5*k2,c,ramp)
        k4,_=rhs(t+dt,s+dt*k3,c,ramp)
        v=s+dt/6*(k1+2*k2+2*k3+k4)
        states[ix]=v
        hit=v[:,2]<=0
        if hit.any():
            # Event solution on a continuous extension of RK4.
            kk=ix[hit];u0=s[hit]
            p1,p2,p3,p4=[r[hit]*dt for r in [k1,k2,k3,k4]]
            B=-1.5*p1+p2+p3-.5*p4
            C=(2./3.)*(p1-p2-p3+p4)
            z=u0[:,2:3]/(u0[:,2:3]-v[hit,2:3])
            for _ in range(4):
                z-= (u0[:,2:3]+z*(p1[:,2:3]+z*(B[:,2:3]+z*C[:,2:3])))/(p1[:,2:3]+z*(2*B[:,2:3]+3*z*C[:,2:3]))
            final=u0+z*(p1+z*(B+z*C))
            assert z.min()>=0 and z.max()<=1. and np.abs(final[:,2]).max()<1.e-6
            states[kk]=final
            last[kk]=t+dt*z[:,0]
            done[kk]=True
            _,m=rhs(last[kk],final,controls[kk],ramp)
            record(kk,last[kk],final,m,True)
    assert done.all(),(n,done.sum(),states[~done,2])
    out=a.copy()
    out['step']=dt;out['ramp']=ramp;out['seconds']=last
    out['lon']=states[:,0];out['lat']=states[:,1]
    out['air_work']=states[:,7]
    out['work_error']=.5*(sat.dot(states[:,3:6],states[:,3:6])-sat.dot(s0[3:],s0[3:]))-states[:,6]
    out['az'],_,d=g.inv(np.full(n,A.x),np.full(n,A.y),states[:,0].copy(),states[:,1].copy())
    out['km']=d/1000
    out['fpm']=A.h/last/.00508
    for name in maxk:
        out[name+'_hi']=maxk[name];out[name+'_lo']=mink[name]
    out['within']=(out.cas_hi<=330)&(out.mach_hi<=.89)&(out.n_hi<=1.3)&(out.gs_hi<=500)
    out['down']=out.sink_lo>0
    assert (out.air_work<0).all() and (out.drag_lo>0).all()
    return out,pd.concat(tracks,ignore_index=True) if keep else None
if __name__=='__main__':
    r,_=simulate(design())
    print('Max residual J/kg',abs(r.work_error).max())
    print(r.groupby(['bank','older']).agg({'within':'sum','down':'sum','seconds':'max','km':['min','max']}))
    print(r[r.within].groupby(['bank','extra']).agg({'down':'sum','seconds':'max','km':['min','max']}))
    r.to_csv(P/'cases.csv',index=False,float_format='%.12g')
