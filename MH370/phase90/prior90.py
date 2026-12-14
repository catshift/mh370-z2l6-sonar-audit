"""Reconnect a stored cruise profile exactly at the earlier nominal exhaustion time. No map use in fit."""
from inspect90 import *
sys.path.insert(0,str(R/'phase70'))
import fuel70 as ft
from scipy.optimize import least_squares
from functools import lru_cache
r=ft.r
cr=ft.cr
T0=cr.TARGET
BEFORE=T1-T0
@lru_cache(None)
def row(i):
    if isinstance(i,tuple):
        ref,fl,slow=i
        a=pd.read_csv(R/'phase17'/'forward_fits.csv.gz').iloc[[ref]].copy()
        assert a.hold.iloc[0]=='last'
        a['fl']=float(fl);a['slow']=float(slow)
        h=r.model(*next(iter(a.groupby(r.KEYS)))[0])
        return (*r.unpack(a,h),h)
    a=pd.read_csv(R/'phase17'/'forward_fits.csv.gz').iloc[[i]].copy()
    assert a.trajectory.iloc[0]==i and a.hold.iloc[0]=='last'
    k=next(iter(a.groupby(r.KEYS)))[0];h=r.model(*k)
    s,m,p=r.unpack(a,h)
    return s,m,p,h
def estimate(i,params,step=80.,detail=False):
    s,m,_,h=row(i)
    p=np.atleast_2d(params)
    ns=len(p)
    a,b=np.repeat(s,ns),np.repeat(m,ns)
    z=cr.calc(a,b,h,p,jobs=min(ns,6),step=step,turnstep=step*9/80.,detail=True)
    score,x,unodes,t,us=z
    u,bt,bf,path,at,pars=cr.segment(a,b,h,p,step=step,more=[T0])
    j=int(np.searchsorted(at,T0))
    assert at[j]==T0
    y=path[:,j]
    # Truncate the proxy at the actual final powered state, before its virtual last leg.
    # h.altitude handles the surviving flight levels. Height for virtual final legs is immaterial after slicing.
    slack,kg,gap,hi,lo=cr.proxy(h,x,path[:,:j+1],at[:j+1])
    out=score.copy()
    out['initial']=h.initial
    out['orig_kg']=score.kg
    out['used']=kg
    out['over']=kg-h.initial
    out['revised_gap']=gap
    out['revised_slack']=slack
    out['revised_score']=out.fit+(slack/h.fuel)**2+(gap/.01)**2
    out['x0']=y[:,0];out['y0']=y[:,1];out['v0']=y[:,7];out['h0']=y[:,9]*1000;out['a0']=r.no.track(y)%360
    if detail:return out,u,bt,bf,at
    return out
def residual(i,p):
    s,m,_,h=row(i)
    x=np.atleast_2d(p);n=len(x)
    f=cr.calc(np.repeat(s,n),np.repeat(m,n),h,x,jobs=min(n,6))
    b=estimate(i,x)
    assert np.max(abs((f[:,:-2]**2).sum(1)-b.fit))<1e-6
    f[:,-2]=b.over/5
    f[:,-1]=b.revised_gap/.01
    return f
def refit(i):
    s,m,u,h=row(i)
    keys,limits,steps=h.limits()
    # Latitude and longitude of the unflown virtual endpoint are kept fixed.
    j=np.array([k!='lon' for k in keys])
    scale=np.array(steps)[j]
    def fill(t):
        p=np.repeat(u,len(np.atleast_2d(t)),axis=0)
        p[:,j]=t
        return p
    def f(q):return residual(i,fill(q))[0]
    def jac(q):
        mat=np.diag(scale)
        v=residual(i,fill(np.vstack([q+mat,q-mat])))
        return ((v[:len(q)]-v[len(q):])/(2*scale[:,None])).T
    low,high=np.asarray(limits).T
    sol=least_squares(f,u[0,j],jac=jac,x_scale='jac',bounds=(low[j],high[j]),max_nfev=25)
    return fill(sol.x)
def results():
    rows=[]
    for i in [7161,8689,10627]:
        a=row(i)[2];b=refit(i)
        for step in [80.,20.,5.]:
            t=estimate(i,np.vstack([a,b]),step)
            t['tid']=i;t['step']=step;t['adjusted']=[0,1]
            rows.append(t)
    d=pd.concat(rows,ignore_index=True)
    assert not d.flag.any()
    d.to_csv(P/'parents.csv',index=False,float_format='%.12g')
    print(d[['tid','step','adjusted','score','revised_score','revised_gap','revised_slack','over','x0','y0','v0','h0','a0']].round(5).to_string(index=False))
if __name__=='__main__':results()
