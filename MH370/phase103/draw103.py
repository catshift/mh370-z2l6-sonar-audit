"""Replay the two Monte Carlo measures with the stated generator, in the stated order."""
from grid103 import *
from time import perf_counter
from scipy.special import gammaln
def fp(x):return np.asarray(x,dtype=np.float32)
def loglike(y):
    w=fp(np.interp(y,fp(LAT),fp(WA)))
    for a,b in PARS:
        m=fp(gammaln(2.)-gammaln(1.5)-.5*np.log(3*np.pi)-np.log(b))
        q=(y-fp(a))/fp(b)
        w+=m-2*np.log1p(q*q/3)
    return w
def run():
    rng=np.random.default_rng(20261214)
    count=3750000
    q=endpoints()
    cs=np.cumsum(q.weight.to_numpy());cs[-1]=1.
    t0=perf_counter()
    records=[]
    sums=np.zeros((2,*shape));lost=np.zeros(2)
    def gaussian(m,s):return fp(m)+fp(s)*rng.standard_normal(np.size(m),dtype=np.float32)
    def add(j,u,d,y):
        lat=y+d*fp(np.interp(u,fp(A),fp(N)))*fp(1/60)
        w=np.exp(fp(5.5)+loglike(lat)).astype('d')
        i=np.floor((u+360.)*.5).astype('i4')
        k=np.floor((d+80.)*.5).astype('i4')
        ok=(i>=0)&(k>=0)&(i<shape[0])&(k<shape[1])
        ix=i[ok]*shape[1]+k[ok]
        sums[j]+=np.bincount(ix,w[ok],minlength=prior.size).reshape(shape)
        lost[j]+=w[~ok].sum()
    def mix(m,s,w):
        v=rng.random(count,dtype=np.float32)
        idx=np.searchsorted(np.cumsum(w),v,side='right')
        return gaussian(m[idx],s[idx])
    for j in range(20):
        y=mix(MU,STD,W)
        u=fp(np.interp(y,fp(Y),fp(A)))
        d=mix(last(),np.array([5.6,14.]),[.75,.25])
        add(0,u,d,y)
        pick=np.searchsorted(cs,rng.random(1250000),side='right')
        u=gaussian(q.s.values[pick],3.)
        d=gaussian(q.d.values[pick],3.)
        add(1,u,d,fp(np.interp(u,fp(A),fp(Y))))
        a,b=map(normalize,sums)
        m=.75*a+.25*b
        r=measures('mc%02d'%(j+1),a,b)
        r.update(draws=(j+1)*5000000,prior_max=abs(m-prior).max(),prior_tv=abs(m-prior).sum()*.5,
            dropa=lost[0]/(sums[0].sum()+lost[0]),dropb=lost[1]/(sums[1].sum()+lost[1]))
        records.append(r)
        if (j+1)%5==0:print(j+1,'sec',round(perf_counter()-t0,2),'TV',r['prior_tv'],flush=True)
    np.savez_compressed(C103/'draws.npz',a=a,b=b)
    print(records[-1],flush=True)
    pd.DataFrame(records).to_csv(P103/'draws.csv',index=False,float_format='%.12g')
if __name__=='__main__':run()
