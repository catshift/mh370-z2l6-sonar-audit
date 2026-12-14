"""Mask within the tested narrow band, including holes attached to any map edge.
For the full-resolution mask this is a row-run intersection, not polygon buffering."""
from regions import *
def clipped(m,p):
    j,a,b=st.integers(p,m.x,m.y)
    ok=a<b
    j,a,b=[k[ok] for k in (j,a,b)]
    u=j*st.width+a;v=j*st.width+b
    i0=np.searchsorted(m.ends,u,side='right')
    i1=np.searchsorted(m.starts,v,side='left')
    n=i1-i0
    assert min(n)>=0 and max(n)<1000
    q=np.repeat(np.arange(len(n)),n)
    k=i0[q]+np.arange(len(q))-np.repeat(np.cumsum(n)-n,n)
    lo=np.maximum(m.starts[k],u[q])-j[q]*st.width
    hi=np.minimum(m.ends[k],v[q])-j[q]*st.width
    assert (hi>lo).all()
    r=np.stack([j[q],lo,hi-1],axis=1).astype('i4')
    actual=np.sum((hi-lo)*m.area[j[q]])
    seen,inside=m.calc(p)
    assert abs(actual-(inside-seen))<1.e-7
    return r,actual,inside
def calculate(m,w,ft,phase,diag=True):
    p=band(*FOCUS,-w,w,ft)
    r,area,inside=clipped(m,p)
    ids,n=st.label(r,diag)
    sizes=np.bincount(ids,weights=(r[:,2]-r[:,1]+1)*m.area[r[:,0]])
    totals=np.bincount(ids,weights=r[:,2]-r[:,1]+1)
    idx=np.argsort(ids,kind='stable')
    edges=np.searchsorted(ids[idx],np.arange(len(sizes)+1))
    keep=np.flatnonzero(totals>=4)
    records=[]
    for k in keep:
        t=r[idx[edges[k]:edges[k+1]]]
        rec=st.describe(t,m.x,m.y)
        assert rec['cells']==totals[k]
        records.append(dict(k=k,km2=sizes[k],**rec))
    b=pd.DataFrame(records).sort_values('rad_m',ascending=False).reset_index(drop=True)
    pts=sh.points(*base.xy(b.x.values,b.y.values))
    b['s'],b['r']=arc.offset(b.x.values,b.y.values)
    b['boundary_m']=sh.distance(pts,p.boundary)*1000.
    assert b.boundary_m.min()>=0
    b['at_edge']=b.boundary_m<=(b.rad_m+12)
    meta=dict(phase=phase,w=w,ft=ft,rule=8 if diag else 4)
    info=dict(**meta,sampled=inside,shape=p.area,area=area,count=n,largest=sizes.max(),n4=len(b),total4=b.km2.sum(),
        max_radius=b.rad_m.max(),n25=(b.rad_m>=25).sum(),n50=(b.rad_m>=50).sum(),n100=(b.rad_m>=100).sum(),
        core25=b.core_25m_km2.sum(),core50=b.core_50m_km2.sum())
    if not phase and ft<0 and diag and w==15:
        src=st.table()
        # Match points by containing bounding box and nearest centre in the whole mosaic table.
        for j in b.index[b.km2>=.003]:
            x=b.loc[j,'x'];y=b.loc[j,'y']
            a=src[(src.south<=y)&(src.north>=y)&(src.west<=x)&(src.east>=x)]
            if len(a):
                i=np.argmin(np.hypot(a.x-x,a.y-y))
                b.loc[j,'full_id']=a.iloc[i].id
        b.to_csv(ROOT/'inside15.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    d=b.iloc[:20].copy()
    for k,v in meta.items():d[k]=v
    print(meta,n,round(area,4),round(sizes.max(),5),round(b.rad_m.max(),2),info['n50'],flush=True)
    return info,d
def main():
    out=[];details=[]
    for phase in range(3):
        m=st.Measure(phase)
        choices=[(10,-1,True),(15,-1,True),(15,-1,False)]
        if phase==0:choices+=[(15,40000,True),(15,20000,True),(10,0,True)]
        for w,ft,diag in choices:
            a,b=calculate(m,w,ft,phase,diag)
            out.append(a);details.append(b)
    pd.DataFrame(out).to_csv(ROOT/'gap_summary.csv',index=False,float_format='%.8f')
    pd.concat(details,ignore_index=True).to_csv(ROOT/'gap_top.csv',index=False,float_format='%.8f')
if __name__=='__main__':main()
