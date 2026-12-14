"""One-dimensional velocity perturbation of an exploratory parent. All old scores recomputed."""
from fuel70 import *
from functools import lru_cache
from scipy.optimize import brentq
REF='last_2010_8192'
@lru_cache()
def template():
    r0=r.data('last')
    p=r0[r0.case.eq(REF)].copy()
    k,p=next(iter(p.groupby(r.KEYS)))
    h=r.model(*k)
    z=pd.read_csv(P70/'revised.csv.gz')
    q=z[(z.id==9)&(z.old_case==REF)]
    assert len(q)==1 and len(p)==1
    return p,h,q
def calc(deltas,family=0,step=80.,bridge_step=2.,jobs=4):
    p,h,q=template()
    a=p.iloc[np.zeros(len(deltas),int)].copy().reset_index(drop=True)
    w=q.iloc[np.zeros(len(deltas),int)].copy().reset_index(drop=True)
    delta=np.asarray(deltas)
    a.mach+=delta
    if family==1:a['change']-=delta
    if family==2:a['change']-=delta*2
    if family==3:
        # Keep 19:41 roughly fixed with a small change in the construction latitude.
        a['south']+=(T1-6062.906)*295*delta/111000.
    S0,M0,u=r.unpack(a,h)
    lo,hi=np.array(h.limits()[1]).T
    assert np.all((u>=lo-1.e-8)&(u<=hi+1.e-8))
    s=cr.calc(S0,M0,h,u,jobs=jobs,step=step,turnstep=step*9/80,detail=True)[0]
    info=oldlegs(a,h,step)
    for c in info:w[c]=info[c]
    for k in ['score','slack','kg','clip']:w['old_'+k]=s[k]
    w=test(w,step=bridge_step)
    w=revised(w,step=bridge_step)
    w['delta']=delta;w['family']=family;w['step']=step
    w['replaced_score']=s.fit+(w.minutes/h.fuel)**2+(w.gap_new/.01)**2
    for k in s:
        w['prior_'+k]=s[k]
    return w
def run():
    parts=[];roots=[]
    for fam in [0,1,2,3]:
        d=np.linspace(-.0025,.0025,51)
        a=calc(d,fam);parts.append(a)
        z=a.over.to_numpy();idx=np.flatnonzero(z[:-1]*z[1:]<=0)
        if not len(idx):continue
        i=idx[abs(d[idx]).argmin()]
        def f(d0):return calc([d0],fam,jobs=1).over.iloc[0]
        root=brentq(f,d[i],d[i+1],xtol=2.e-11)
        for h in [80.,40.,20.]:
            t=calc([root],fam,step=h,bridge_step=.5)
            roots.append(t)
    q=pd.concat(parts,ignore_index=True)
    q.to_csv(P70/'perturb.csv.gz',index=False,float_format='%.10f',compression={'method':'gzip','mtime':0})
    k=['family','delta','step','old_score','replaced_score','over','old_clip','gap_new','old_dt','old_df','high','low','ok']
    print(q[(q.family==0)&(abs(q.delta)<.00055)][k].round(6).to_string(index=False),flush=True)
    if roots:
        a=pd.concat(roots,ignore_index=True)
        a.to_csv(P70/'roots.csv',index=False,float_format='%.12f')
        print(a[k].round(6).to_string(index=False))
if __name__=='__main__':run()
