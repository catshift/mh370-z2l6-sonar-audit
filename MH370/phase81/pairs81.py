"""Test the mirrored nonzero panels, and whether all outlying panels share the same strip."""
from blue81 import *
from scipy.spatial.distance import cdist
from scipy.ndimage import binary_closing
def plates():
    p=pd.read_csv(ROOT/'phase80'/'plates.csv.gz')
    q=p[(p.series=='single')&(p.sensor=='Go')].copy().reset_index(drop=True)
    q['s'],q['c']=sc(q.cx.to_numpy(),q.cy.to_numpy())
    return q
def bilateral(q,limit=.03):
    a=q[q.km2>=limit].copy().reset_index(drop=True)
    result=[]
    for r in a.itertuples():
        for v in a.itertuples():
            if r.value!=v.value or abs(r.s-v.s)>.25 or not .6<=v.c-r.c<=2:continue
            result.append(dict(limit=limit,value=r.value,a=r.id,b=v.id,ax=r.cx,ay=r.cy,bx=v.cx,by=v.cy,
                s=.5*(r.s+v.s),c=.5*(r.c+v.c),ds=abs(r.s-v.s),dc=v.c-r.c,area=r.km2+v.km2))
    res=pd.DataFrame(result)
    if not len(res):return res
    # Report matched candidates as well as a unique, minimum offset greedy pairing.
    taken=set()
    res['unique_pair']=False
    for t in res.sort_values('ds').itertuples():
        if t.a not in taken and t.b not in taken:
            taken.update([t.a,t.b])
            res.loc[t.Index,'unique_pair']=True
    x,y=inv(*plane(res.s.to_numpy(),res.c.to_numpy()))
    res['x']=x;res['y']=y
    return res
def displacement():
    # Counts only: pixel values >=1. Nothing inferred about how these values were assigned.
    d=samples()
    q=d[(d.foot>=9)&(d.alt==0)].copy()
    q['s'],q['c']=sc(q.x.to_numpy(),q.y.to_numpy())
    pair=bilateral(plates());p=pair[pair.unique_pair]
    print('pairs',len(p),'area',p.area.sum(),flush=True)
    print(p[['value','a','b','s','c','ds','dc','area']].round(3).to_string(index=False))
    w=pd.concat([bilateral(plates(),v) for v in [.01,.02,.03,.04,.05,.1]],ignore_index=True)
    w.to_csv(P81/'pairs.csv',index=False,float_format='%.8f')
    a=pd.read_csv(ROOT/'phase79'/'sites.csv')
    f=a.loc[a.id.isin(['F03','F04','F06','F07','F08'])].copy()
    # Search 3 km from the landmarks to allow a single joined mark to span multiple bilateral interruptions.
    rows=[]
    short=q[(q.s>=-35)&(q.s<80)&(q.c>=-6.5)&(q.c<10.5)]
    for val in [243,253,255,50,'all']:
        subset=short[short.value==val] if val!='all' else short
        for height in [9,21]:
            sel=subset[subset.foot>=height]
            for t in [1.,2.,3.,5.]:
                near=cKDTree(f[['s','c']]).query(sel[['s','c']])[0]
                band=abs(sel.c-5)<=1.3
                sampled=sel.a.sum()
                rows.append(dict(value=val,box=height,r=t,n=len(sel),km2=sampled,line=sel.a[band].sum(),
                   near=sel.a[near<=t].sum(),share=sel.a[near<=t].sum()/max(1.e-10,sampled)))
    pd.DataFrame(rows).to_csv(P81/'contrast.csv',index=False,float_format='%.9f')
    # Shift the entire sequence of five marks together, along and across line. Each overlap counted only once.
    sites=f[['s','c']].to_numpy()
    loc=p[['s','c']].to_numpy()
    rows=[]
    for axis in (0,1):
        for shift in np.arange(-200,201)*(0.1 if axis==0 else .02):
            changed=sites.copy();changed[:,axis]+=shift
            m=cdist(changed,loc)
            for rad in (1.,1.5,2.,3.,4.):
                overlap=m.min(axis=0)<=rad
                rows.append(dict(axis=axis,shift=shift,r=rad,pairs=overlap.sum(),landmarks=(m.min(axis=1)<=rad).sum(),area=p.area.to_numpy()[overlap].sum()))
    pd.DataFrame(rows).to_csv(P81/'roll.csv',index=False,float_format='%.8f')
    print('plate total',d.a[(d.alt==0)&(d.foot>=9)&(d.value==243)].sum())
    print('5 km corridor at 243',q.a[(q.value==243)&(abs(q.c-5)<=1.3)&(q.s>=-35)&(q.s<80)].sum())
    # Compare each of the five with GA 2022 controls and isolated non-sequence marks.
    out=[]
    for t in a[(a.kind!='void')|(a.id=='B0006')].itertuples():
        dist=np.hypot(q.s-t.s,q.c-t.c)
        w=np.hypot(p.s-t.s,p.c-t.c)
        j=w.idxmin()
        for r in (.5,1.,2.,3.,4.):
            h=q[dist<=r]
            out.append(dict(id=t.id,r=r,total=h.a.sum(),a243=h.a[h.value==243].sum(),a253=h.a[h.value==253].sum(),
             near=w.min(),a=p.loc[j,'a'],b=p.loc[j,'b'],separation=p.loc[j,'dc']))
    pd.DataFrame(out).to_csv(P81/'reference.csv',index=False,float_format='%.8f')
if __name__=='__main__':displacement()
