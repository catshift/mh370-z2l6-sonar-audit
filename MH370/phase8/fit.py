"""Small bounded least-squares problems with common residual layout and independent parameters."""
import numpy as np
def sq(z):return np.einsum('ij,ij->i',z,z)
def product(z,b):return np.einsum('ijk,ik->ij',z,b)
def stepmat(A,b,lo,hi):
    """Feasible active-set solve for a strictly convex quadratic starting at zero."""
    n,d=lo.shape
    q=np.linalg.solve(A,b[...,None])[...,0]
    free=np.flatnonzero(((q<lo)|(q>hi)).any(1))
    if not len(free):return q
    active=np.zeros_like(q,dtype='i')
    active[lo==hi]=2
    w=np.zeros_like(q)
    identity=np.eye(d)[None,:,:]
    for it in range(4*d+4):
        i=free
        B=(active[i]!=0)
        ref=w[i]*B
        mat=A[i]*(~B[:,None,:])*(~B[:,:,None])+identity*B[:,None,:]
        vec=np.where(B,ref,b[i]-product(A[i],ref))
        sol=np.linalg.solve(mat,vec[...,None])[...,0]
        sol=np.where(B,ref,sol)
        # Stop at the first bounding plane crossed by this step.
        diff=sol-w[i]
        cross=(sol<lo[i])|(sol>hi[i])
        r=np.full_like(diff,2.)
        np.divide(np.where(diff>0,hi[i],lo[i])-w[i],diff,out=r,where=cross&(diff!=0))
        col=r.argmin(1)
        alpha=np.clip(r.min(1),0.,1.)
        constrained=cross.any(1)
        w[i]=np.clip(w[i]+alpha[:,None]*diff,lo[i],hi[i])
        ix=i[constrained];jx=col[constrained]
        if len(ix):
            high=sol[constrained,jx]>hi[ix,jx]
            w[ix,jx]=np.where(high,hi[ix,jx],lo[ix,jx])
            active[ix,jx]=np.where(high,1,-1)
        # A previously fixed variable may now point inward. Release it before stopping.
        good=i[~constrained]
        if len(good):
            grad=product(A[good],w[good])-b[good]
            z=np.where(abs(active[good])==1,active[good]*grad,0.)
            release=z.max(1)>1.e-10*(1.+np.max(abs(b[good]),axis=1))
            active[good[release],z[release].argmax(1)]=0
            free=np.r_[ix,good[release]]
        else:free=ix
        if not len(free):break
    q[((q<lo)|(q>hi)).any(1)]=w[((q<lo)|(q>hi)).any(1)]
    return np.clip(q,lo,hi)
def optimize(fun,p,limits,inc,iterations=16,central=False,damping=.001,debug=False):
    """fun(ids, p) returns one residual vector per row. Tolerates duplicate ids for differences."""
    n,d=p.shape
    lim=np.asarray(limits,'d')
    if lim.shape==(d,2):lim=np.broadcast_to(lim,(n,d,2))
    assert lim.shape==(n,d,2) and np.all(lim[:,:,1]>=lim[:,:,0])
    lo,hi=lim[:,:,0],lim[:,:,1]
    p=np.clip(p,lo,hi)
    ix=np.arange(n)
    h=np.asarray(inc,'d')
    damp=np.full(n,float(damping))
    M=fun(ix,p)
    score=sq(M)
    assert np.isfinite(score).all()
    stalled=np.zeros(n,'i')
    active=ix
    for it in range(iterations):
        i=active
        if not len(i):break
        def trial(sgn):
            return fun(np.tile(i,d),(p[i][None,:,:]+sgn*np.diag(h)[:,None,:]).reshape(-1,d)).reshape(d,len(i),-1).transpose(1,2,0)
        J=(trial(1)-trial(-1))/(2*h) if central else (trial(1)-M[i,...,None])/h
        T=J.transpose(0,2,1)
        H=T@J
        g=product(T,M[i])
        dg=H.diagonal(axis1=1,axis2=2)
        # Each problem has independent damping and active bound set.
        mat=H+np.eye(d)[None,:,:]*(damp[i,None,None]*np.maximum(dg,1.e-12)[:,None,:])
        q=stepmat(mat,-g,lo[i]-p[i],hi[i]-p[i])
        P=np.clip(p[i]+q,lo[i],hi[i])
        r=fun(i,P);s=sq(r)
        gain=score[i]-s
        pred=score[i]-sq(M[i]+product(J,q))
        rho=gain/np.maximum(1.e-12,pred)
        ok=gain>0.
        if ok.any():
            ids=i[ok];p[ids]=P[ok];score[ids]=s[ok];M[ids]=r[ok]
        damp[i]=np.clip(damp[i]*np.where(rho>.7,.3,np.where(rho<.2,6.,1.)),1.e-7,1.e8)
        slow=(np.abs(gain)<1.e-7*(1+score[i])) | (abs(pred)<1.e-9*(1+score[i]))
        stalled[i]=np.where(slow,stalled[i]+1,0)
        active=i[(stalled[i]<2)&(damp[i]<1.e7)]
        if debug:print(it,len(i),score.min(),np.round(np.percentile(score,[10,50,90]),3))
    return p,score,damp
