"""Analytic bands around each 0.01 degree cell, enclosing the entire cell as a disk."""
from pathlib import Path
import sys
P65=Path(__file__).resolve().parent
C65=P65/'.cache';C65.mkdir(exist_ok=True)
sys.path.insert(0,str(P65.parent/'phase64'))
from belts import *
def grid():
    return dict(np.load(C65/'grid.npz'))
PAD=.8
def extra(case,pad=PAD):
    rule,kt,e,fpm,H=CASES[case]
    return rule,kt,e+pad,fpm,H
def ranges(x,y,case,pad=PAD,dh=.004,knots=False):
    v=radial(x,y,*extra(case,pad),0.,dh,knots=knots)
    d=np.linalg.norm(S-sat.frame(x,y,0.)[0],axis=1)
    return np.maximum(v[:-1]-d,d-v[-1])
def quick(x,y,case):
    # A 508 m bin envelope contains all nested bins. Exact knots on it sit inside every
    # interval envelope that includes those heights. Only refine the unresolved points.
    # 508 m = 127 x 4 m and divides each of 6096, 9144 and 12192 m.
    a=ranges(x,y,case,dh=.508)
    b=ranges(x,y,case,dh=.508,knots=True)
    assert np.max(a-b)<1.e-7
    result=a<=0
    idx=np.flatnonzero((result&(b>0)).any(axis=0))
    for j in range(0,len(idx),180):
        q=idx[j:j+180]
        f=ranges(x[q],y[q],case)
        assert np.max(a[:,q]-f)<1.e-7 and np.max(f-b[:,q])<1.e-7
        result[:,q]=f<=0
    return result,len(idx)
def check(d):
    # A straight line in lon/lat coordinates bounds the geodesic to every interior
    # point; both line elements are <=112 km/degree, so the radius is <=792 m.
    assert 112*np.hypot(.005,.005)<PAD
    x,y=d['x'],d['y']
    assert max(np.max(G.inv(x,y,x+a,y+b)[2]) for a in [-.005,.005] for b in [-.005,.005])<PAD*1000
def run():
    d=grid();check(d)
    x,y=d['x'],d['y']
    test=np.flatnonzero((d['group']>0)|(np.arange(len(x))%327==0))
    b=np.flatnonzero(d['group']>0)
    base=np.where(d['group']>0)[0]
    cases=[];details=[]
    for name in CASES:
        series=[];finer=0
        for j in range(0,len(x),6000):
            t,n=quick(x[j:j+6000],y[j:j+6000],name)
            series.append(t);finer+=n
        z=np.hstack(series)
        r=[]
        for j in range(0,len(test),150):
            w=test[j:j+150];r.append(ranges(x[w],y[w],name))
        g=np.hstack(r)
        assert np.array_equal(g<=0,z[:,test])
        assert np.all(np.diff(z.astype(int),axis=0)>=0)
        np.savez_compressed(C65/(name+'.npz'),mask=z)
        p=np.searchsorted(test,base)
        for k,angle in enumerate(TURNS):
            for group in (1,2,3,4):
                t=d['group'][b]==group
                loc=b[t]
                part=g[k,p[t]]
                s=part<=0
                ar=d['a'][loc]
                cases.append(dict(case=name,turn=angle,id='A'+str(group),n=len(loc),left=int(s.sum()),area=ar.sum(),
                                kept=ar[s].sum(),pct=100*ar[s].sum()/ar.sum(),lo=part.min(),hi=part.max()))
        print(name,finer,z.sum(axis=1),flush=True)
        details.append(g[:,p])
    t=pd.DataFrame(cases)
    t.to_csv(P65/'pockets.csv',index=False,float_format='%.8f')
    np.savez_compressed(P65/'evidence.npz',**{k:v[b] for k,v in d.items()},
               cases=np.array(list(CASES)),turns=np.array(TURNS),slant_margin_km=np.stack(details))
    print(t.query("id=='A1'").pivot(index='case',columns='turn',values='kept').round(1).to_string())
if __name__=='__main__':run()
