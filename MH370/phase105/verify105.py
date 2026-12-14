"""Offline integral, coefficient, and 2907 x 192 bound checks without weather or source archives."""
from pathlib import Path
import json,numpy as np,pandas as pd
P=Path(__file__).resolve().parent
def unpack(u):
    T=45.;g=9.80665;end=8.027/T
    edges=np.sort(np.r_[np.arange(11)/10,end])
    w=np.diff(edges)
    d,h,S=np.array(u['d']),np.array(u['h']),int(u['S'])
    e=np.array([0.,0.,1.])
    # Independent vectorized calculation. Integral h from a to 1 via overlap lengths.
    t=edges[:-1,None]+np.linspace(0.,1.,129)*w[:,None]
    span=np.clip(edges[1:]-t[:,:,None],0.,w)
    val=d[:3]+(1.-t[:,:,None])*d[3:6]+(edges[1:]<=end)[:,None,None]*d[6]*e-span@h
    L=w@np.trapezoid(np.linalg.norm(val,axis=2),dx=1/128.,axis=1)
    assert L>0
    U=w@h
    bias=-w@((edges[:-1]+w/2)*h[:,2]+S/(g*T)*np.linalg.norm(h,axis=1))
    v=U-d[:3]-d[3:6]-e*d[6]
    vel=(10*(np.linalg.norm(v[:2])+np.linalg.norm(d[:2]))+5*abs(v[2])+2*abs(d[2])+5*abs(d[6]))/(g*T)
    pos=(1000*np.linalg.norm(d[3:5])+200*abs(d[5]))/(g*T*T)
    return np.r_[d,U/(g*T),bias,vel,pos]/L
def verify():
    u=json.loads((P/'dual.json').read_text())
    a=pd.read_csv(P/'coefficients.csv')
    b=pd.read_csv(P/'states.csv.gz')
    assert len(u)==len(a)==192 and len(b)==5729
    assert np.array_equal(a.speed,[z['S'] for z in u])
    coef=np.array([unpack(z) for z in u])
    e=abs(coef-a.iloc[:,1:].to_numpy()).max()
    assert e<1.e-9
    h=b[b.kind=='b'];q=b[b.kind=='a']
    assert len(h)==2907 and len(q)==2822
    assert q.glide37.min()>203 and q.glide37.max()<224
    v=np.column_stack((h[a.columns[1:11]].to_numpy(),np.ones(len(h))))
    y=v@coef[:,:11].T
    err=[]
    for S in (0,270,300,330):
        use=(a.speed==0)|(a.speed==S)
        for label,penalty in [('raw',0.),('loose',coef[:,-2:].sum(axis=1))]:
            got=(y-penalty)[:,use].max(axis=1)
            err.append(abs(got-h[label+str(S)].values).max())
    assert max(err)<2.e-8
    print('Witnesses, recovery states, maximum errors',len(u),len(h),e,max(err))
if __name__=='__main__':verify()
