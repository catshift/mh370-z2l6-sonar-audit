"""Explore paired endpoint solutions over orientation, state and bias corners. Not a joint prior."""
from terminal import *
from itertools import product
WARM=[(0.,0.),(17.,17.),(23.,17.),(80.,77.),(130.,130.),(136.,130.)]
ERROR=[(0.,0.),(-28.,-28.),(18.,18.),(-28.,18.),(18.,-28.)]
KEYS=['f1','f2','coef1','coef2','rate1','rate2','diff','mean_g','fall','dbt','df_level','dcomp','need1','need2']
def horizontal(fine=False):
    if fine:
        rows=[np.arange(22.,41.01,.25),[1.5,3.048,6.096,9.144,12.192],
             [100.,250.,350.,430.,500.],np.arange(0.,360.,5.),[0.],[0.]]
    else:
        rows=[np.arange(22.,41.01),[1.5,3.048,6.096,9.144,12.192],
             [100.,250.,350.,430.,500.],np.arange(0.,360.,15.),[-12.,0.,12.],[-25.,0.,25.]]
    z=np.stack([q.ravel() for q in np.meshgrid(*rows,indexing='ij')],axis=1)
    z=z[(z[:,2]+z[:,5])<=500.]
    return z.T
def grid():
    tags=[]
    for key,plus,stale,delay,fine,choices in [
          ('main',1,0.,0.,False,ERROR),('alt_nom',0,0.,0.,False,ERROR),
          ('short',1,0.,-62.,False,[ERROR[0],*ERROR[-2:]]),
          ('long',1,0.,62.,False,[ERROR[0],*ERROR[-2:]]),
          ('straight',1,0.,0.,True,[ERROR[0]]),('lagHalf',1,.5,0.,False,[ERROR[0],*ERROR[-2:]]),
          ('lagAll',1,1.,0.,False,[ERROR[0],*ERROR[-2:]])]:
        yield key,plus,stale,delay,fine,choices
def bounds(q,mask):
    record={'n':np.sum(mask),'below':np.sum(q['h2'][mask]<0.),'nonpositive':np.sum(q['rate2'][mask]<=0.),
        'slowing':np.sum(q['diff'][mask]<=0.),'too_fast':np.sum(q['total2'][mask]>300.)}
    for k in KEYS:
        v=q[k][mask]
        record[k+'_min']=v.min()
        record[k+'_max']=v.max()
    return record
def main():
    out=[];examples=[];start=time.time()
    for key,plus,stale,delay,fine,choices in grid():
        s,h,kt,b,t,dk=horizontal(fine)
        i=np.unique(np.column_stack([s,h]),axis=0,return_inverse=True)
        x=bto_x(*i[0].T,delay)[i[1].ravel()]
        masks={'all':np.ones(len(x),bool),'south':(s>=32)&(s<=39)&(b>=150.)&(b<=210.)&(kt>=250.),
            'fixed':(t==0.)&(dk==0.)}
        print(key,len(s),round(time.time()-start,1),flush=True)
        for ((w1,w2),(r1,r2)) in product(WARM,choices):
            q=solution(x,s,h,kt,b,t,dk,w1,w2,r1,r2,plus,stale)
            check({k:v[::311] for k,v in q.items()},plus,stale)
            meta=dict(test=key,nom=plus,lag=stale,delay=delay,w1=w1,w2=w2,err1=r1,err2=r2)
            for name,mask in masks.items():out.append(dict(**meta,zone=name,**bounds(q,mask)))
            for metric,fn in [('min_g','mean_g'),('max_g','mean_g'),('min1','rate1'),('max1','rate1'),('min2','rate2'),('max2','rate2')]:
                j=np.argmax(q[fn]) if metric.startswith('max') else np.argmin(q[fn])
                examples.append(dict(**meta,extreme=metric,**{k:v[j] for k,v in q.items() if k not in meta}))
        df=pd.DataFrame(out)
        df.to_csv(ROOT/'end_bounds.csv',index=False,float_format='%.7f')
        pd.DataFrame(examples).to_csv(ROOT/'end_extrema.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    print(df.query("zone=='all'").groupby('test').agg({'n':'sum','rate1_min':'min','rate2_min':'min','mean_g_min':'min','mean_g_max':'max','slowing':'sum','below':'sum'}))
    print('elapsed',time.time()-start)
if __name__=='__main__':main()
