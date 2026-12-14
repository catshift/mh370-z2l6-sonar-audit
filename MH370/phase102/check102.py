"""Validate selected distance estimates by a rectangular read, independent of the tiled mask."""
from margins102 import *
def directgeo(f,x,y,target,out):
    mx,my=ga.scales(y)
    a=f.transform
    u,v=(~a)*(x,y)
    wi=int(np.ceil((target*1.01+20)/(a.a*mx)))
    wj=int(np.ceil((target*1.01+20)/(-a.e*my)))
    ix=int(u)+np.arange(-wi,wi+1)
    iy=int(v)+np.arange(-wj,wj+1)
    value=ga.usable(ga.readij(f,ix,iy))
    # Enumerate every target cell within a slack local planar bound, including diagonals.
    dx=(a.c+a.a*(ix+.5)-x)*mx
    dy=(a.f+a.e*(iy+.5)-y)*my
    close=(dx[None,:]**2+dy[:,None]**2)<(target*1.005+3)**2
    j,i=np.where(close&(value!=out))
    assert len(i)>0
    d=geod.inv(np.full(len(i),x),np.full(len(j),y),a.c+a.a*(ix[i]+.5),a.f+a.e*(iy[j]+.5))[2]
    return d.min()
def run():
    p=groups();checks=[]
    m=pd.read_csv(P102/'margins.csv')
    with ga.ExitStack() as st:
        for name,q in p.groupby('label'):
            if name=='SW':continue
            n=m[(m.group==name)&(m.sensor!='nearest')].sort_values('min_m').iloc[0]
            f=st.enter_context(rio.open(ga.mask_tif(n.sensor)))
            src=st.enter_context(rio.open(ga.tif(n.sensor)))
            sup=np.load(ROOT/'phase6'/('blocks_'+n.sensor+'.npz'))['support']
            d=ranges(f,sup,q.x.values,q.y.values,bool(n.inside))
            assert abs(d.min()-n.min_m)<1.e-5
            order=np.argsort(d)
            for ix in [0,len(d)//2,len(d)-1]:
                j=order[ix];t=q.iloc[j]
                value=directgeo(src,t.x,t.y,d[j],bool(n.inside))
                checks.append(dict(group=name,sensor=n.sensor,i=t.i,j=t.j,x=t.x,y=t.y,rank=ix,border=d[j],direct=value,delta=d[j]-value))
    a=pd.DataFrame(checks)
    print(len(a),'native comparisons',a.delta.abs().max())
    assert a.delta.abs().max()<1.e-4
    a.to_csv(P102/'checks.csv',index=False,float_format='%.12g')
if __name__=='__main__':run()
