"""Velocity-ball support functions strengthen the impulse test.
The certificate is checked on a triangular velocity kernel. No trajectory is discretized.
"""
from impulse83 import *
def schedule(s,n=10):
    return np.unique(np.r_[np.linspace(0.,1.,n+1),s])
def data(edges,s):
    a=edges[:-1];b=edges[1:];w=b-a
    B=np.zeros((len(w),2,3,7+len(w)*3))
    B[:,:,:,:3]=np.eye(3)
    t=np.stack([a,b],axis=1)
    B[:,:,:,3:6]=(1.-t)[:,:,None,None]*np.eye(3)
    B[:,:,2,6]=(b<=s)[:,None]
    for j in range(len(w)):
        B[:,:,:,7+j*3:10+j*3]=-np.clip(b[j]-t,0,w[j])[:,:,None,None]*np.eye(3)
    return w,(a+b)*.5,B
def support(m,d0,s,v0,T,S,n=10):
    # Optimize an approximate homogeneous dual objective. The verification below is independent.
    edges=schedule(s,n)
    w,mid,B=data(edges,s)
    C=(v0/(g*T)-np.outer(mid,[0.,0.,1.]))*w[:,None]
    p=np.r_[m,C.ravel()]
    q=S/(g*T)
    # Scale variables to reduce conditioning effects between the force and velocity tests.
    scale=np.r_[np.ones(7),np.repeat(1/np.sqrt(w),3)]
    def objective(z):
        u=z*scale
        h=u[7:].reshape(-1,3)
        k=B@u
        norm=np.sqrt(np.sum(k*k,axis=-1)+1.e-13)
        hn=np.sqrt(np.sum(h*h,axis=-1)+1.e-12)
        J=.5*np.sum(norm*w[:,None])
        F=.5*J**2-p@u+q*w@hn
        Jprime=.5*np.einsum('ijk,ijkl,i->l',k/norm[:,:,None],B,w)
        grad=J*Jprime-p
        grad[7:]+=(q*w[:,None]*h/hn[:,None]).ravel()
        return F,grad*scale
    a=np.r_[d0*(d0@m),np.zeros(len(w)*3)]
    opt=minimize(objective,a,jac=True,method='L-BFGS-B',options={'maxiter':350,'ftol':1.e-13,'gtol':1.e-8})
    out=scale*opt.x
    return out[:7],out[7:].reshape(-1,3)
def check(m,d,h,s,v0,T,S,nsub=24):
    edges=schedule(s,len(h)-1)
    left=edges[:-1];right=edges[1:]
    assert len(h)==len(left)
    # For piecewise-constant test field h, integral from t to 1 is exactly piecewise-linear.
    mesh=np.linspace(left,right,nsub+1).T
    tail=np.maximum(0,right-np.maximum(mesh[:,:,None],left))@h
    b=d[:3]+(1-mesh)[:,:,None]*d[3:6]-tail
    b[right<=s,:,2]+=d[6]
    denom=np.diff(edges)@np.trapezoid(np.linalg.norm(b,axis=2),dx=1/nsub,axis=1)
    vfree=v0-np.outer(.5*(left+right)*g*T,[0.,0.,1.])
    extra=np.diff(edges)@(np.sum(h*vfree,axis=1)-S*np.linalg.norm(h,axis=1))/(g*T)
    return (d@m+extra)/denom
def run():
    df=pd.read_csv(P/'bounds.csv').query('seconds==45 and not ignore_second')
    v=cruise(T1,origin)
    rows=[];certs=[]
    for i,z in enumerate(df.itertuples()):
        m=np.array([getattr(z,'m'+str(j)) for j in range(7)])
        d0=np.array([getattr(z,'d'+str(j)) for j in range(7)])
        v0=np.r_[v[:,i],-z.sink1]
        for S in [270.,280.,290.,300.,310.,330.,360.]:
            s=D/45.
            d,h=support(m,d0,s,v0,45.,S)
            if check(m,d,h,s,v0,45.,S)<z.load_lower:d=d0;h=h*0.
            bound=check(m,d,h,s,v0,45.,S)
            rows.append(dict(rank=i+1,ground3_cap=S,bound=bound,base=z.load_lower))
            certs.append(dict(rank=i+1,S=S,m=m.tolist(),v=v0.tolist(),d=d.tolist(),h=h.tolist()))
    a=pd.DataFrame(rows)
    a.to_csv(P/'capped.csv',index=False,float_format='%.9f')
    (P/'witnesses.json').write_text(json.dumps(certs,separators=(',',':'))+'\n',encoding='utf8')
    print(a.pivot(index='rank',columns='ground3_cap',values='bound').round(3))
if __name__=='__main__':run()
