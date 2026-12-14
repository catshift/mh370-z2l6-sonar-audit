"""Test a seam inferred from cross-line changes by measuring along-line changes."""
from pathlib import Path
import sys
P100=Path(__file__).resolve().parent
sys.path.insert(0,str(P100.parent/'phase99'))
from seam99 import *
def rates(q):
    x=q.ravel()
    ok=(x!=0)&(x!=243)
    res=dict(ncell=len(x),share0=np.mean(x==0),share243=np.mean(x==243),other=np.mean(ok),
             std_other=x[ok].std() if ok.any() else np.nan,
             distinct=np.median([len(np.unique(t[(t!=0)&(t!=243)])) for t in q]))
    return res
def classify():
    s,c=lattice();a,b=slices(s,image79(),c)
    rows=[]
    for k in [0,243]:
        d=measure(s,a,b,k)
        for tag,q in [('all',d.minlen>=100),('near600',(d.minlen>=100)&d.pair_ok&(d.edge==600)),
                 ('near1000',(d.minlen>=100)&d.pair_ok&(d.edge==1000)),
                 ('miss',(d.minlen>=100)&~d.pair_ok)]:
            if not q.any():continue
            for lo,hi in [(200,550),(650,950),(1050,1150)]:
                h=np.concatenate([a[q,lo//5:hi//5],b[q,lo//5:hi//5]])
                rows.append(dict(code=k,tag=tag,n=q.sum(),low=lo,high=hi,**rates(h)))
    out=pd.DataFrame(rows)
    out.to_csv(P100/'bands.csv',index=False,float_format='%.10g')
    print(out[out.tag.str.startswith('near')].round(4).to_string(index=False))
def comp(h,k):
    x=h[:-2*k];y=h[2*k:]
    valid=(x!=0)&(x!=243)&(y!=0)&(y!=243)
    d=np.where(valid,abs(x.astype('f')-y),0.)
    return uniform_filter1d(d.sum(1)/np.maximum(1,valid.sum(1)),3,mode='nearest')
def local():
    s,c=lattice()
    q=(s>=33.5)&(s<37.5)
    z=image79()[:,q];s=s[q]
    rows=[];scores=[]
    for off in [0,-1600,1600,-3200,3200,-4800,-6400]:
        for side,h in zip(['NW','SE'],slices(s,z,c,offset=.001*off)):
            for lo,hi in [(350,550),(650,950),(1050,1150)]:
                for k in [2,3,5]:
                    r=comp(h[:,lo//5:hi//5],k)
                    t=s[k:-k];ok=abs(t-36)<=.5
                    a=np.argmax(r*ok);b=np.argmax(r)
                    # Positions at middle range only. "best" is the peak over the 4 km window.
                    u=off+(lo+hi)*(-.5 if side=='NW' else .5)
                    x,y=inv(*plane(t[a],centre(t[a])+.001*u))
                    rows.append(dict(off=off,side=side,low=lo,high=hi,diff=k*5,peak=t[a],value=r[a],
                         med=np.median(r),best=t[b],maximum=r[b],x=x,y=y))
                    if off==0 and k==3:
                        scores.append(pd.DataFrame(dict(s=t,side=side,low=lo,high=hi,mean=r)))
    result=pd.DataFrame(rows)
    result.to_csv(P100/'changes.csv',index=False,float_format='%.10g')
    pd.concat(scores).to_csv(P100/'along.csv.gz',index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    print(result.query('off==0 and (diff==15 or low==650)').round(4).to_string(index=False))
if __name__=='__main__':local();classify()
