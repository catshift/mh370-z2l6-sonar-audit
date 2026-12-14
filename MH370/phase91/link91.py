"""Cross-test the early VIIRS ray, old cruise solutions, proxy fuel and actual exhaustion point."""
from pathlib import Path
import sys
P91=Path(__file__).resolve().parent
sys.path.insert(0,str(P91.parent/'phase90'))
from grid90 import *
import ray as ray19
import overpass as op
def cross(i,p,step=20.):
    s,m,_,h=row(i)
    a=np.atleast_2d(p)
    n=len(a)
    k,v=np.repeat(s,n),np.repeat(m,n)
    score,rev,_,_,us=cr.calc(k,v,h,a,step=step,turnstep=step*9/80.,detail=True)
    pars=dict(zip(h.limits()[0],a.T))
    dt=np.zeros(n)
    for _ in range(7):
        assert abs(dt).max()<95.
        b=r.query(h,v,pars,rev,t=op.t0+dt,start1941=us[:,0],step=step,turnstep=step*9/80.)
        u=op.cart(b[:,0],b[:,1],b[:,9]);dt2=op.next_dt(u,dt)
        if _<6:dt=dt2
    x,y=op.project(u,dt)
    assert abs(dt-dt2).max()<.0001 and not b[:,15].any()
    return dt,x,y,r.geod(x,y,*op.o.L0)
def residual91(i,p,light,balanced):
    s,m,_,h=row(i)
    x=np.atleast_2d(p)
    n=len(x)
    f,delta=ray19.residual(h,np.repeat(s,n),np.repeat(m,n),x,sight=ray19.RAY,jobs=min(n,6))
    b=estimate(i,x)
    assert np.max(abs((f[:,:-2]**2).sum(1)-b.fit))<.00001
    f[:,-2]=b.over/5 if balanced else b.revised_slack/h.fuel
    f[:,-1]=b.revised_gap/.01
    return np.column_stack([f,delta]) if light else f
def adjust(i,light,balanced):
    s,m,u,h=row(i)
    keys,limits,steps=h.limits()
    free=np.array([k!='lon' for k in keys])
    if not light and not balanced:return u
    scale=np.asarray(steps)[free]
    def fill(t):
        p=np.repeat(u,len(np.atleast_2d(t)),axis=0)
        p[:,free]=t
        return p
    def f(q):return residual91(i,fill(q),light,balanced)[0]
    def jac(q):
        mat=np.diag(scale)
        v=residual91(i,fill(np.vstack([q+mat,q-mat])),light,balanced)
        return ((v[:len(q)]-v[len(q):])/(2*scale[:,None])).T
    low,high=np.asarray(limits).T
    sol=least_squares(f,u[0,free],jac=jac,x_scale='jac',bounds=(low[free],high[free]),max_nfev=30)
    return fill(sol.x)
def eval91(i,model,p,step):
    x,y=site()
    b=estimate(i,p,step)
    b['tid']=i[0] if isinstance(i,tuple) else i
    b['model']=model;b['step']=step
    b['scan_dt'],b['px'],b['py'],b['miss']=cross(i,p,step)
    b['combined']=b.revised_score+b.miss**2
    az,_,dist=G.inv(*[v.copy() for v in np.broadcast_arrays(b.x0,b.y0,x,y)])
    b['leg']=dist*.001;b['bend']=(az-b.a0+180)%360-180
    return b
def run():
    a=parents()
    ids=list(dict.fromkeys([7161,8689,6021,6024,6031,6042]+a.loc[(a.leg-40).abs().groupby(a.parent).idxmin()].tid.tolist()))
    rows=[]
    for i in ids:
        for flag1,flag2,name in [(0,0,'locked'),(0,1,'balance'),(1,0,'ray'),(1,1,'joint')]:
            p=adjust(i,flag1,flag2)
            b=eval91(i,name,p,20.)
            rows.append(b)
        print(i,*[(round(t.revised_score.iloc[0],2),round(t.miss.iloc[0],3),round(t.over.iloc[0],1)) for t in rows[-4:]],flush=True)
        pd.concat(rows,ignore_index=True).to_csv(P91/'solutions.csv',index=False,float_format='%.13g')
    d=pd.concat(rows,ignore_index=True)
    print(d.groupby('model').agg(dict(tid='size',miss='min',revised_score='min',combined='min')))
if __name__=='__main__':run()
