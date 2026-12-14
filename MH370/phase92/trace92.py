"""Recover lift, drag and bank only from the saved positions, using a five-point stencil."""
from fall92 import *
def inverse(a):
    # Independent of the integrated velocities. Subtract a common origin before differencing.
    q=a.iloc[:-1]
    assert np.max(abs(np.diff(q.dt)-1.))<1.e-7
    r,_,_,_,up=sat.frame(q.x.values,q.y.values,q.h.values*.001)
    r=(r-r[:1])*1000
    v=(r[:-4]-8*r[1:-3]+8*r[3:-1]-r[4:])/12
    acc=(-r[:-4]+16*r[1:-3]-30*r[2:-2]+16*r[3:-1]-r[4:])/12
    # Discard stencils touching the transition.
    q=q.iloc[2:-2]
    wx=f.sample(A.t+q.dt.values,q.x.values,q.y.values,q.h.values)
    _,_,e,n,u=sat.frame(q.x.values,q.y.values)
    W=wx['east'][:,None]*e+wx['north'][:,None]*n+wx['up'][:,None]*u
    air=v-W;U=sat.unit(air)
    g2=np.sin(sat.R*q.y.values)**2
    g0=9.7803253359*(1+.00193185265*g2)/np.sqrt(1.-sat.E*g2)-3.086e-6*q.h.values
    F=acc+g0[:,None]*u+2*np.cross([0.,0.,f.OMEGA],v)
    L=sat.unit(np.cross(U,np.cross(u,U)))
    R=np.cross(U,L)
    dyn=.5*wx['rho']*sat.dot(air,air)*f.WING/f.MASS
    p=dict(cl=np.linalg.norm(np.cross(U,F),axis=1)/dyn,cd=-sat.dot(F,U)/dyn,
           bank=np.rad2deg(np.arctan2(sat.dot(F,R),sat.dot(F,L))))
    ix=q.dt.values>=7
    r=dict(case=q.case.iloc[0],samples=ix.sum())
    for k,x in p.items():r[k+'_max']=np.max(abs(x[ix]-q[k].values[ix]))
    return r
if __name__=='__main__':
    a=pd.DataFrame([inverse(g) for _,g in pd.read_csv(P/'track.csv.gz').groupby('case')])
    print(a.sum()['samples'],a.max().to_dict())
    a.to_csv(P/'inverse.csv',index=False,float_format='%.11g')
