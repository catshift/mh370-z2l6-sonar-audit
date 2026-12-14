"""Deterministic integration, independent of Monte Carlo noise. Normal-CDF mass on subcells."""
from grid103 import *
from scipy.sparse import csr_matrix
@lru_cache()
def sub(r=1):
    a=np.linspace(se[0],se[-1],len(S)*r+1)
    b=np.linspace(de[0],de[-1],len(D)*r+1)
    return a,b,drift(coords(a[:-1,None]+1/r,b[:-1]+1/r)[1])
def integrate(g,r,dr=True):
    z=g*sub(r)[2] if dr else g
    return z.reshape(len(S),r,len(D),r).sum((1,3))
def modelA(r=2,dr=True):
    a,b,_=sub(r)
    lat=np.interp(a,A,Y)
    left=np.diff(ndtr((lat[:,None]-MU)/STD),axis=0)@W
    right=np.diff(ndtr((b[:,None]-last())/np.array([5.6,14.])),axis=0)@np.array([.75,.25])
    return normalize(integrate(np.outer(left,right),r,dr))
def matrix(axis,pts,sd):
    step=axis[1]-axis[0]
    v=np.ceil(8.5*sd/step).astype(int)
    key=np.floor((pts-axis[0])/step).astype(int)[:,None]+np.arange(-v,v+1)
    ok=(key>=0)&(key<len(axis)-1)
    a=(axis[0]-pts[:,None]+step*key)/sd
    w=ndtr(a+step/sd)-ndtr(a)
    ok&=w>0.
    i,j=np.where(ok)
    return csr_matrix((w[i,j],(i,key[i,j])),shape=(len(pts),len(axis)-1))
def modelB(u,d,w,r=2,sd=3.,dr=True):
    a,b,_=sub(r)
    total=np.zeros((len(a)-1,len(b)-1))
    for j in range(0,len(u),10000):
        k=slice(j,j+10000)
        left=matrix(a,u[k],sd)
        right=matrix(b,d[k],sd).multiply(w[k,None])
        total+=(left.T@right).toarray()
    return normalize(integrate(total,r,dr))
def pool(q,r=2,sd=3.,dr=True):
    return modelB(q.s.to_numpy(),q.d.to_numpy(),q.weight.to_numpy(),r,sd,dr)
def blockcontrib(q,i,j,sd=3.,r=2):
    # Weight of each B row in a given 10 NM tile after latitude and sonar conditioning.
    a,b,g=sub(r)
    sx=slice(i*5*r,(i+1)*5*r+1)
    sy=slice(j*5*r,(j+1)*5*r+1)
    left=np.diff(ndtr((a[sx,None]-q.s.values)/sd),axis=0)
    right=np.diff(ndtr((b[sy,None]-q.d.values)/sd),axis=0)
    surv=1-pod[i*5:i*5+5,j*5:j*5+5]
    quality=g[sx.start:sx.stop-1,sy.start:sy.stop-1]*np.repeat(np.repeat(surv,r,axis=0),r,axis=1)
    return q.weight.values*np.sum(left*(quality@right),axis=0)
def phases(p):
    # All complete 5 x 5 windows on the original grid. Only the lattice origin varies.
    u=np.pad(p,((1,0),(1,0))).cumsum(0).cumsum(1)
    sums=u[5:,5:]-u[5:,:-5]-u[:-5,5:]+u[:-5,:-5]
    rows=[]
    for i in range(5):
        for j in range(5):
            t=sums[i::5,j::5]
            k,l=np.unravel_index(t.argmax(),t.shape)
            s=se[5*k+i]+5;d=de[5*l+j]+5
            x,y=coords(s,d)
            sep=G.inv(x,y,targets.center_lon[0],targets.center_lat[0])[2]/1.e3
            rows.append(dict(offset_s=2*i,offset_d=2*j,center_s=s,center_d=d,x=x,y=y,shift_km=sep,
                          prob=t.max(),top10=np.sort(t.ravel())[-10:].sum(),included=t.sum()))
    return pd.DataFrame(rows)
def run():
    p=endpoints()
    rows=[]
    for r in [1,2,4,8]:
        a=modelA(r);b=pool(p,r)
        rows.append(measures(f'sub{r}',a,b))
        print(r,rows[-1]['tv'],rows[-1]['prob_det'],rows[-1]['win_p'],flush=True)
    a=modelA(2);b=pool(p,2)
    for sd in [1.,2.,4.,5.,8.,10.]:
        rows.append(measures('jitter'+str(sd),a,pool(p,2,sd)))
    for w in [0.,.5,.8,.85,.9,.95,.99,1.]:rows.append(measures('share'+str(w),a,b,w))
    q=pd.DataFrame(rows)
    q.to_csv(P103/'integrated.csv',index=False,float_format='%.12g')
    print(q[['case','prob_det','after_b','win_i','win_j','win_p','top10','orig10_kept','sq01_rank']].round(5).to_string(index=False))
    o=phases(published)
    o.to_csv(P103/'origins.csv',index=False,float_format='%.12g')
    print(o.groupby(o.center_d>0).agg(n=('prob','size'),low=('prob','min'),high=('prob','max'),km=('shift_km','max')))
if __name__=='__main__':run()
