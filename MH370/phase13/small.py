"""Smaller out-of-sample mask islands under a frozen cross-track model."""
from sections import *
from regions import GEOD
def tiny():
    runs,h=st.read(0)
    p,n=st.label(runs,True)
    x,y=st.grid(0)
    count=runs[:,2]-runs[:,1]+1
    area=st.cell_area(y)/100.
    km2=np.bincount(p,weights=count*area[runs[:,0]])
    t=np.flatnonzero((km2>=.0004)&(km2<.003))
    totals=np.bincount(p,weights=count)[t]
    cx=np.bincount(p,weights=count*(x[runs[:,1]]+x[runs[:,2]])*.5)[t]/totals
    cy=np.bincount(p,weights=count*y[runs[:,0]])[t]/totals
    s,r=arc.offset(cx,cy)
    q=pd.DataFrame(dict(code=t,km2=km2[t],cx=cx,cy=cy,s=s,r=r))
    q=q.query("35.75<=s<=37.35 and 14<=r<=32").copy().reset_index(drop=True)
    print('all small',len(t),'area',len(q),flush=True)
    assert not set(q.code).intersection(st.table().code)
    k=np.flatnonzero(np.isin(p,q.code)); order=k[np.argsort(p[k],kind='stable')]
    l=np.searchsorted(p[order],q.code.values,side='left')
    r=np.searchsorted(p[order],q.code.values,side='right')
    q['normal']=arc.normal(q.s.values)[1]
    q['id']=['U%05d'%i for i in range(len(q))]
    rows=[]
    with gd.rio.Env(GDAL_CACHEMAX=500000000),ExitStack() as stack:
        files=opens(stack)
        for i,v in enumerate(q.itertuples()):
            group=runs[order[l[i]:r[i]]]
            rec=st.describe(group,x,y)
            a=pd.Series({**v._asdict(),**rec})
            extra=stats_one(a,group,x,y,files)
            rows.append({**extra,'rad_m':rec['rad_m']})
    q=q.merge(pd.DataFrame(rows),on='id',validate='one_to_one')
    q.to_csv(ROOT/'small.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    print('half ring',len(q[q.DHJ>=.5]),flush=True)
    return q
def pairs_at(q,shift,b,m):
    # Increase s = SW. Only move the member with larger r. All distances measured on WGS84.
    x,y,n=q.cx.values,q.cy.values,q.normal.values
    if shift:
        a,c=GEOD.fwd(x,y,n-90.,np.full(len(y),float(shift)))[:2]
    else:a,c=x,y
    lo=cKDTree(points(x,y));hi=cKDTree(points(a,c))
    d=lo.sparse_distance_matrix(hi,1.55,output_type='ndarray')
    i,j=d['i'],d['j']
    sz=q.km2.values
    keep=(q.r.values[i]<q.r.values[j])&(sz[i]>=sz[j]*.5)&(sz[j]>=sz[i]*.5)
    i,j=i[keep],j[keep]
    az,_,dist=GEOD.inv(x[i],y[i],a[j],c[j])
    nom=(n[i]+n[j])*.5
    along=-np.sin(np.deg2rad(az-nom))*dist
    r=(q.r.values[i]+q.r.values[j])*.5*1852.
    s=(q.s.values[i]+q.s.values[j])*.5
    index=np.rint((r-b)/m).astype(int)
    v=pd.DataFrame(dict(lo=q.id.values[i],hi=q.id.values[j],s=s,mid=r,separation=dist,along=along,line=index,
        off=r-b-m*index,minimum_dhj=np.minimum(q.DHJ.values[i],q.DHJ.values[j]),shift=shift))
    return v.query("abs(along)<=100 and 300<=separation<=1500").copy()
def analyze(q):
    z=pd.read_csv(ROOT/'peaks.csv').query("part=='all'").iloc[0]
    w=[]
    for shift in range(-10000,10001,1000):
        tab=pairs_at(q,shift,z.origin,z.pitch)
        w.append(tab)
    a=pd.concat(w,ignore_index=True)
    a.to_csv(ROOT/'small_pairs.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    rows=[]
    for b in [0.,.5]:
        for low,high in [(300,1500),(600,850)]:
            for delta in range(-10000,10001,1000):
                x=a[(a.minimum_dhj>=b)&(a['shift']==delta)&a.separation.between(low,high)]
                v=dict(half=b,dmin=low,dmax=high,shift=delta,n=len(x),distinct=len(set(x.lo)|set(x.hi)),even=(x.line%2==0).sum())
                for width in [50,100,200]:
                    t=x.loc[x.off.abs()<=width]
                    v['n'+str(width)]=len(t);v['even'+str(width)]=(t.line%2==0).sum()
                rows.append(v)
    out=pd.DataFrame(rows)
    assert out.query('half==0 and dmin==300').n.sum()==len(a)
    out.to_csv(ROOT/'small_control.csv',index=False)
    print(out[out['shift']==0].to_string(index=False))
    print(out.query("half==.5 and dmin==600 and shift!=0")[['n','n50','n100','n200','even50']].agg(['min','median','mean','max']).to_string())
if __name__=='__main__':analyze(tiny())
