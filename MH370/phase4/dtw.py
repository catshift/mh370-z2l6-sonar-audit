"""Banded dynamic time warping for multiple equal-length series, using squared errors."""
import numpy as np
def dtw(x,ref,radius=3):
    n,m=x.shape
    assert m==len(ref)
    a=np.full((m+1,n),np.inf)
    b=np.full((m+1,n),np.inf)
    a[0]=0
    x=np.ascontiguousarray(x.T,dtype='d')
    for i in range(1,m+1):
        b[max(0,i-radius-1)]=np.inf
        for j in range(max(1,i-radius),min(m,i+radius)+1):
            b[j]=np.minimum(np.minimum(a[j-1],a[j]),b[j-1])+(x[i-1]-ref[j-1])**2
        a,b=b,a
    return np.sqrt(a[m])
def slow(x,y,radius):
    n,m=len(x),len(y)
    table=np.full((n+1,m+1),np.inf)
    table[0,0]=0.
    for i,xx in enumerate(x,1):
        for j,yy in enumerate(y,1):
            if abs(i-j)<=radius:
                table[i,j]=(xx-yy)**2+min(table[i-1,j],table[i,j-1],table[i-1,j-1])
    return np.sqrt(table[-1,-1])
if __name__=='__main__':
    rng=np.random.default_rng(3)
    for m in (1,5,20,155):
        for r in (0,1,3,8):
            z=rng.normal(size=(5,m))
            y=rng.normal(size=m)
            assert np.allclose(dtw(z,y,r),[slow(t,y,r) for t in z])
    print('banded DTW verified')
