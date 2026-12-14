"""A dual lower bound valid for arbitrary integrable 3-D accelerations in the local flat approximation.
The maximizer need not be exact. Convex piecewise trapezoids overbound the norm integral.
"""
from glide83 import *
from scipy.linalg import null_space
from scipy.optimize import minimize
g=9.80665
def unit(x):
    return x/np.maximum(np.linalg.norm(x,axis=-1,keepdims=True),1.e-16)
def kernel(s,n):
    v=[np.linspace(a,b,n+1) for a,b in [(0,s),(s,1)]]
    w=np.concatenate([(b-a)/n*np.r_[.5,np.ones(n-1),.5] for a,b in [(0,s),(s,1)]])
    B=np.zeros((len(w),3,7))
    B[:,:,:3]=np.eye(3)
    B[:,:,3:6]=(1.-np.concatenate(v))[:,None,None]*np.eye(3)
    B[:n+1,2,6]=1.
    return B,w
def certificate(m,s,omit=False):
    B,w=kernel(s,48)
    if omit:m=m[:6];B=B[:,:,:6]
    basis=null_space(m[None,:])
    origin=m/(m@m)
    def fun(x):
        r=B@(origin+basis@x)
        J=np.sum(np.linalg.norm(r,axis=1)*w)
        grad=np.einsum('ij,ijk,i->k',unit(r),B,w)@basis
        return J,grad
    sol=minimize(fun,np.zeros(basis.shape[1]),jac=True,method='BFGS',tol=1.e-10)
    d=origin+basis@sol.x
    if omit:d=np.r_[d,0.]
    # 4096 intervals, split at the discontinuity. A trapezoid is exact for each affine component.
    grid,weights=kernel(s,2048)
    upper=weights@np.linalg.norm(grid@d,axis=1)
    d/=upper
    return d
def moments(start,finish,dpos,vs,D,T):
    z=np.array([0.,0.,1.])
    return np.r_[(finish-start)/(g*T)+z,(dpos/T-start)/(g*T)+.5*z,(vs-start[2])/(g*T)+D/T]
def bulk():
    uv=cruise(T1,origin)
    altitude=level*.03048
    bt,bf,*_,f1=sat.link(T1,*origin,altitude,*uv,details=True)
    fall=(bf-182)/f1
    x2=origin+D*rates(origin,uv)
    later=fall+50.
    for _ in range(5):
        h2=altitude-.0005*D*(fall+later)
        bt2,bf2,*_,f2=sat.link(T2,*x2,h2,*uv,details=True)
        later=(bf2+2)/f2
    # Independent flat-Earth recovery displacement consistent with the WGS84 rates used in the replay.
    u,v,T=ncep(T1,rec,origin)
    dp=np.vstack([45.*vel(heading,.8*np.sqrt(A*T),u,v),(rec-level)*30.48])
    _,_,end,w=glidepath('ncep')
    end=np.vstack([end,-w])
    start=np.vstack([uv,-fall])
    rows=[]
    for i in range(5):
        for t in [45.,60.,90.]:
            for drop in (False,True):
                # At fixed original recovery coordinates and velocities. The two longer times are sensitivity tests.
                a,b,c=start[:,i],end[:,i],dp[:,i]
                m=moments(a,b,c,-later[i],D,t)
                d=certificate(m,D/t,drop)
                v=d@m
                safe=(abs(d[2]+d[5]+d[6])/f1[i]+abs(d[6])/f2[i])/(g*t)
                dv0=np.linalg.norm(d[:2]+d[3:5])/(g*t)
                dv1=np.linalg.norm(d[:2])/(g*t)
                pos=np.linalg.norm(d[3:5])/(g*t*t)
                dz=abs(d[5])/(g*t*t)
                # Independent errors on vertical rates equivalent to 15 Hz. Horizontal speed vectors +/-10 m/s.
                rows.append(dict(rank=i+1,seconds=t,ignore_second=drop,bt1_res=bt[i]-18400,
                   bt2_res=bt2[i]-18380,bt2_alt=bt2[i]-18410,sink1=fall[i],sink2=later[i],sink_end=w[i],
                   drop=-c[2],mean_sink=-c[2]/t,speed1=np.linalg.norm(a[:2]),
                   speed_end=np.linalg.norm(b[:2]),heading_change=delta[i],load_lower=v,
                   relaxed_15hz_10ms=v-15*safe-10*(dv0+dv1),
                   relaxed_1km_200m=v-1000*pos-200*dz,
                   **{f'm{j}':k for j,k in enumerate(m)},**{f'd{j}':k for j,k in enumerate(d)}))
    df=pd.DataFrame(rows)
    df.to_csv(P/'bounds.csv',index=False,float_format='%.11f')
    print(df.query("not ignore_second and seconds==45").iloc[:,:17].round(3).to_string(index=False))
    print(df.pivot(index='rank',columns=['seconds','ignore_second'],values='load_lower').round(4))
if __name__=='__main__':bulk()
