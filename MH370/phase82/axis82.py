"""Longitudinal group deletion and independent central seam test on pixels outside the marked groups."""
from pathlib import Path
import sys
P82=Path(__file__).resolve().parent
sys.path.insert(0,str(P82.parent/'phase81'))
from pairs81 import *
from scipy.ndimage import uniform_filter1d
def pairlist():
    v=pd.read_csv(P81/'pairs.csv')
    return v[v.unique_pair]
def grouped(v):
    q=v[abs(v.c-5)<1.3].sort_values('s').copy()
    q['block']=np.cumsum(np.r_[1,np.diff(q.s.values)>3])
    return q
def reg82():
    records=[];alloc=[]
    for limit,a in pairlist().groupby('limit'):
        q=grouped(a)
        if q.block.nunique()<3:continue
        beta,base=np.polyfit(q.s,q.c,1)
        q['fit']=q.s*beta+base
        q['resid_m']=(q.c-q.fit)*1000
        for j,d in q.groupby('block'):
            train=q[q.block!=j]
            pred=np.polyval(np.polyfit(train.s,train.c,1),d.s)
            q.loc[d.index,'test_m']=1000*(d.c-pred)
            rec=dict(limit=limit,block=j,n=len(d),s=d.s.mean(),c=d.c.mean(),start=d.s.min(),end=d.s.max(),
                km2=d.area.sum(),ds=abs(d.ds).max(),worst_m=max(abs(d.c-pred))*1000,mean_m=np.mean(abs(d.c-pred))*1000,
                alpha=base,beta=beta)
            rec['x'],rec['y']=inv(*map(float,plane(rec['s'],rec['c'])))
            records.append(rec)
        alloc.append(q)
    v=pd.concat(alloc)
    d=pd.DataFrame(records)
    print(d.query('limit==.03').round(6).to_string(index=False))
    print(v.groupby('limit').agg(block=('block','max'),n=('ds','size'),total=('area','sum'),worst=('test_m',lambda u:abs(u).max()),ds=('ds','max')).round(4))
    d.to_csv(P82/'panels.csv',index=False,float_format='%.10f')
    v.to_csv(P82/'held.csv',index=False,float_format='%.10f')
    return d.query('limit==.03').reset_index(drop=True)
def edges82(d):
    # Are there two edges near the axis away from any selected pair? No adjustment via stripe imagery.
    a,b=d.alpha.iloc[0],d.beta.iloc[0]
    s,c=lattice();z=image79()
    v=z[(c>=1.5)&(c<8.5)]
    c=c[(c>=1.5)&(c<8.5)]
    # Textural and level change along the cross-strip direction in 500m-long segments.
    # Form absolute changes at +/- 15m suppressing missing data, average over the segment.
    # Avoid test segments within 1 km of a paired episode (end points are along-track centers).
    x=s.reshape(-1,100).mean(axis=1)
    pairs=grouped(pairlist().query('limit==.03'))
    far=cdist(x[:,None],pairs[['s']]).min(1)>1.25
    roi=(x>=pairs.s.min())&(x<=pairs.s.max())
    center=a+b*x
    l=v[:-6].astype('f');r=v[6:].astype('f');keep=(l>0)&(r>0)
    score=np.where(keep,abs(l-r),0).reshape(len(c)-6,-1,100).mean(axis=2)
    edge=c[3:-3];score=uniform_filter1d(score,3,axis=0)
    shift=np.arange(-400,401)*.005
    j=np.round((center+shift[:,None]-edge[0])/.005).astype('i4')
    widths=np.arange(15,56) # 75..275 m half-width
    # A symmetric pair cannot score highly from a single discontinuity.
    out=np.zeros(j.shape,'f');which=np.zeros(j.shape,int)
    for k in widths:
        sym=np.minimum(score[j+k,np.arange(len(x))],score[j-k,np.arange(len(x))])
        which=np.where(sym>out,k,which)
        out=np.maximum(out,sym)
    tab=[];detail=[]
    for name,m in [('far',roi&far),('near',roi&~far),('extension',~roi&far)]:
        mat=out[:,m]
        for r0 in [0.,.05,.1,.2]:
            test=mat[abs(shift)<=r0].max(axis=0)
            ctr=np.arange(-1.8,1.8001,.1)
            ctr=ctr[abs(ctr)>.30]
            refs=np.array([mat[abs(shift-v)<=r0+1.e-6].max(axis=0) for v in ctr])
            tab.append(dict(group=name,r=r0,count=len(test),at=test.mean(),avg=refs.mean(),best=refs.mean(axis=1).max(),
                 percentile=np.mean(refs<test),above95=np.sum(test>np.quantile(refs,.95,axis=0))))
        k=(abs(shift)<=.1)
        s0=shift[k][np.argmax(mat[k],axis=0)]
        w0=which[k][:,m][np.argmax(mat[k],axis=0),np.arange(m.sum())]
        detail.append(pd.DataFrame(dict(group=name,s=x[m],c=center[m],fixed=mat[400],local_score=mat[k].max(axis=0),
                        local_offset=s0,local_half=w0*.005,rank=np.mean(mat<mat[400],axis=0))))
    print(pd.DataFrame(tab).round(3).to_string(index=False))
    pd.DataFrame(tab).to_csv(P82/'seam.csv',index=False,float_format='%.8f')
    pd.concat(detail).to_csv(P82/'seams.csv',index=False,float_format='%.8f')
    pd.DataFrame(dict(c=shift,far=out[:,roi&far].mean(axis=1),near=out[:,roi&~far].mean(axis=1),other=out[:,~roi&far].mean(axis=1))).to_csv(P82/'translations.csv',index=False,float_format='%.8f')
if __name__=='__main__':edges82(reg82())
