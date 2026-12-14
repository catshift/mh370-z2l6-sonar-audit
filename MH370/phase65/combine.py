"""Export the phase 36 comparison grid without importing two unrelated modules named scenarios."""
from pathlib import Path
import sys
P=Path(__file__).resolve().parent
C=P/'.cache';C.mkdir(exist_ok=True)
sys.path.insert(0,str(P.parent/'phase36'))
import component as c
import numpy as np
def run():
    d=c.common()
    f,o=c.principal()
    m=c.m
    a=np.load(c.CACHE/'modelA.npz')
    group=sum(int(k[1:])*a[k].astype('u1') for k in a.files)
    assert np.allclose(m.x,85.505+np.arange(1200)*.01)
    assert np.allclose(m.y,-32.005-np.arange(700)*.01)
    assert np.sum(group>0)==sum(a[k].sum() for k in a.files)
    mask=abs(d['arc'])<=40*1.852
    j,i=np.where(mask)
    line=np.where(o[mask]&(m.Y[mask]<-33),f[mask],d['traced'][mask])
    z=dict(x=m.X[mask],y=m.Y[mask],a=m.A[mask],arc=d['arc'][mask],old=d['n'][mask]>=3,
           frac=d['frac'][mask],cap=d['caption'][mask],chart=line,trace=d['traced'][mask],
           ships=c.current()[mask],group=group[mask],i=i,j=j)
    assert (z['group']==1).sum()==584 and z['group'].sum()==group.sum()
    np.savez_compressed(C/'grid.npz',**z)
    print(len(i),np.bincount(z['group']))
if __name__=='__main__':run()
