"""Independent continuous integral check for the velocity certificates and randomized positive controls, offline."""
from pathlib import Path
import json,numpy as np,pandas as pd
P=Path(__file__).resolve().parent
g=9.80665;T=45.;s=8.027/T
I=np.array([0.,0.,1.])
def metric(d,h,m,v,S):
    edges=np.sort(np.r_[np.linspace(0.,1.,11),s])
    widths=np.diff(edges)
    greater=np.cumsum((widths[:,None]*h)[::-1],axis=0)[::-1]
    integ=np.array([0.,0.,0.]);L=0.;B=0.
    for j,(a,b,k) in enumerate(zip(edges[:-1],edges[1:],h)):
        t=np.linspace(a,b,129)
        f=d[:3]-greater[j]+np.outer(1-t,d[3:6])+np.outer(t-a,k)
        if b<=s:f+=d[6]*I
        L+=np.trapezoid(np.linalg.norm(f,axis=1),x=t)
        integ+=k*(b-a)
        B+=np.dot(k,(b-a)*v/(g*T)-(b*b-a*a)*.5*I)-(b-a)*S*np.linalg.norm(k)/(g*T)
    result=(d@m+B)/L
    # Independent endpoint speed perturbations. Bound ignores weak dependence of derived BFO on horizontal speed.
    p=integ-d[:3]-d[3:6]-d[6]*I
    loss_vel=(10*np.linalg.norm(p[:2])+5*abs(p[2])+10*np.linalg.norm(d[:2])+2*abs(d[2])+5*abs(d[6]))/(g*T*L)
    loss_pos=(1000*np.linalg.norm(d[3:5])+200*abs(d[5]))/(g*T*T*L)
    return result,loss_vel,loss_pos
def run():
    df=pd.read_csv(P/'capped.csv')
    rows=[];rng=np.random.default_rng(37083)
    for z,u in zip(json.loads((P/'witnesses.json').read_text()),df.itertuples(),strict=True):
        d,h,m,v=[np.array(z[k]) for k in ['d','h','m','v']]
        assert z['rank']==u.rank and z['S']==u.ground3_cap
        b,x,y=metric(d,h,m,v,z['S'])
        assert u.bound<=b+1.e-7 and b-u.bound<.01
        rows.append(dict(rank=z['rank'],S=z['S'],verified=b,vel=b-x,pos=b-y,joint=b-x-y))
        # Piecewise-constant acceleration. Exact velocity and displacement, speed peak at a node by convexity.
        for j in range(30):
            t=np.sort(np.r_[0.,1.,s,rng.uniform(0,1,12)])
            f=rng.normal(size=(len(t)-1,3))
            V=np.vstack([v,v+np.cumsum((f-I)*np.diff(t)[:,None]*g*T,axis=0)])
            mid=(V[:-1]+V[1:])/2
            pos=np.diff(t)@mid*T
            a=np.r_[(V[-1]-v)/(g*T)+I,(pos/T-v)/(g*T)+.5*I,(V[np.searchsorted(t,s),2]-v[2])/(g*T)+s]
            value=metric(d,h,a,v,np.linalg.norm(V,axis=1).max())[0]
            assert value<=np.linalg.norm(f,axis=1).max()+1.e-10
    out=pd.DataFrame(rows)
    print('positive controls',len(rows)*30)
    print(out.query('S==300').round(4).to_string(index=False))
    out.to_csv(P/'verified.csv',index=False,float_format='%.9f')
if __name__=='__main__':run()
