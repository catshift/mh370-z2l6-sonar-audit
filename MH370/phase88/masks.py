"""Recommended correction alone. Re-use the same 0.01 degree grid and range enclosures."""
from pathlib import Path
import sys
P88=Path(__file__).resolve().parent
sys.path.insert(0,str(P88.parent/'phase65'))
from remaining import *
def run():
    d=grid();check(d)
    RULES.update(main=(co.T2,18380.,43.),main2=(co.T2,18380.,86.))
    x,y=d['x'],d['y']
    keys=['base','double','less']
    CASES.update(base=('main',500,0.,13800,12.192),double=('main2',500,0.,13800,12.192),less=('main',500,0.,10000,12.192))
    a=profiles(keys=keys,dh=.024)
    a.to_csv(P88/'belt.csv',index=False,float_format='%.9f')
    print(a.pivot(index='case',columns='turn',values='percent').round(2),flush=True)
    m=layers(d)
    u=pd.read_csv(P88.parent/'phase71'/'slant.csv')
    ids=np.rint((x-85.505)*100).astype(int)+1200*np.rint((-32.005-y)*100).astype(int)
    sub=np.isin(ids,np.rint((u.x-85.505)*100).astype(int)+1200*np.rint((-32.005-u.y)*100).astype(int))
    assert sub.sum()==646
    m.update(edge=sub,A1=d['group']==1)
    rows=[]
    for key in keys:
        z=np.hstack([quick(x[j:j+6000],y[j:j+6000],key)[0] for j in range(0,len(x),6000)])
        lo,hi={'base':('narrow','either'),'double':('narrow2','either2'),'less':('descent10',None)}[key]
        assert (np.load(C65/(lo+'.npz'))['mask']<=z).all()
        if hi:assert (z<=np.load(C65/(hi+'.npz'))['mask']).all()
        if key=='base':assert not z[:,sub].any()
        for j,angle in enumerate(TURNS):
            for nm in (25,40):
                for name,v in m.items():
                    f=v*d['a']*(abs(d['arc'])<=nm*1.852)
                    ok=f*z[j]
                    rows.append(dict(case=key,nm=nm,turn=angle,layer=name,n=(ok>0).sum(),km2=ok.sum(),
                            total=f.sum(),inner=ok[d['arc']<0].sum()))
        print(key,z.sum(axis=1),flush=True)
    a=pd.DataFrame(rows)
    print(a.query('nm==40 and turn==60').round(2).to_string(index=False))
    a.to_csv(P88/'overlay.csv',index=False,float_format='%.8f')
if __name__=='__main__':run()
