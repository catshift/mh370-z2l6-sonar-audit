"""Aggregate per-day bit masks. All rates are fractions of simulated starts, including exits."""
from search import *
def features(n):
    # Piecewise sensitivities for constant hypothetical daily detection, conditional on intersection.
    return dict(one=n>0,two=n>=2,three=n>=3,mean=n,p10=1-.9**n,p20=1-.8**n,p50=1-.5**n)
def one(v,k):
    return {j:a[k].mean() for j,a in v.items()}
def groups(s,r):
    widths={'within45':abs(r)<=45,'within25':abs(r)<=25,'inner':(r>=-45)&(r<-25),
            'outer':(r>25)&(r<=45),'arc':r==0}
    base=[]
    for a,b in zip(LATITUDES,LATITUDES[1:]):
        for name,w in widths.items():
            k=w&(s>=a)&(s<b)
            base.append((dict(band=f'{a:g}_{b:g}',zone=name,n=k.sum()),k))
    return base
def collect(fields=FIELDS):
    s,r,x,y=releases()
    bands=groups(s,r)
    ix=np.arange(len(s)).reshape(-1,10*NX)
    w0=abs(r[ix[0]])<=45
    blocks=ix[:,w0]
    meta=[];totals=[];profiles=[];days=[];joint=[]
    for field in fields:
        for config in designs(field):
            field,model,k,seed,h=config
            path=case(*config)
            row=dict(key=path,field=field,model=model,K=k,seed=seed,h=h)
            with read(config) as z:
                status=z['status']
                a=np.unpackbits(z['active'],axis=1).astype(bool)
                assert a.shape==(42,len(s))
                meta.append(dict(**row,n=len(s),any=a.any(0).sum(),exits=(status>0).sum(),choices=len(z.files)-1))
                d=a.sum(0)
                p=features(d)
                p.update(early=a[:10].any(0),late=a[10:].any(0),both=a[:10].any(0)&a[10:].any(0),exit=status>0)
                g=pd.DataFrame(dict(south=21.125+.25*np.arange(len(blocks)),
                         **{j:v[blocks].mean(axis=1) for j,v in p.items()}))
                for j,v in row.items():g[j]=v
                profiles.append(g)
                for b,m in bands:
                    if b['zone']!='within45':continue
                    u=a[:,m]
                    hits=u.sum(1)
                    first=u&np.equal(np.cumsum(u,axis=0),1)
                    only=(u&(d[m][None,:]==1)).sum(1)
                    assert first.sum()==(d[m]>0).sum()
                    assert only.sum()==(d[m]==1).sum()
                    for j in np.where(hits>0)[0]:
                        days.append(dict(**row,**b,day=DAYS[j],hits=hits[j],first=first[j].sum(),only=only[j]))
                for template in z.files:
                    if template=='status':continue
                    if template=='active':data=p
                    else:
                        scores=np.unpackbits(z[template],axis=1).sum(0)
                        data=dict(one=scores>0,two=scores>=2,mean=scores)
                    for b,m in bands:
                        if template!='active' and b['zone']!='within45':continue
                        totals.append(dict(**row,scheme=template,**b,**one(data,m)))
                if model=='low' and k==0 and h==.25:
                    for j in [11,12,13,20,21,22,23,24,25,26,27,29,30,31,35,47]:
                        for b,m in bands:
                            if b['zone']!='within45':continue
                            row2=dict(**row,**b,day=j,only=(a[j-11,m]&(d[m]==1)).sum(),hits=a[j-11,m].sum())
                            joint.append(row2)
    for name,t in [('runs',pd.DataFrame(meta)),('bands',pd.DataFrame(totals)),('by_day',pd.DataFrame(days)),('keydays',pd.DataFrame(joint)),('profiles',pd.concat(profiles,ignore_index=True))]:
        t.to_csv(ROOT/(name+'.csv'+('.gz' if len(t)>3000 else '')),index=False,float_format='%.7f',
                 compression=dict(method='gzip',mtime=0) if len(t)>3000 else None)
    q=pd.DataFrame(totals)
    a=q.query("zone=='within45' & scheme=='active' & model=='low' & K==0 & h==.25")
    print(a.pivot(index='field',columns='band',values='one').round(4))
    print(len(q),len(meta),sum(d['n'] for d in meta),sum(d['exits'] for d in meta))
if __name__=='__main__':collect(sys.argv[1:] or FIELDS)
