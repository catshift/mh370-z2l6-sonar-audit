"""Whole-pair and connected-group estimates plus thresholds derived from actual image positions."""
from pairs import *
from itertools import combinations
def spots():
    pts=pd.read_csv(HERE.parent/'phase37'/'plates.csv').query('rating==5')
    z=[]
    for a,b in combinations(pts.itertuples(),2):
        km=geodesic(a.x,a.y,b.x,b.y)
        z.append(dict(a=a.figure,b=b.figure,scene1=a.scene,scene2=b.scene,distance=km))
    f=pd.DataFrame(z)
    f.to_csv(HERE/'phr_distances.csv',index=False,float_format='%.7f')
    print(f.groupby(['scene1','scene2']).distance.agg(['size','min','median','max']).round(3))
    return f.distance.max()
def count(v,upper):
    r=v.r15
    n=len(v)
    if n==0:return dict(n=0,groups=0)
    grp=split(v)
    w=1/np.bincount(grp)[grp]
    def weighted(q):return np.average(q,weights=w)
    i=np.argsort(r.to_numpy())
    median=r.iloc[i[np.searchsorted(np.cumsum(w[i]),w.sum()/2)]]
    return dict(n=n,groups=len(np.unique(grp)),unique_ids=len(set(v.id1)|set(v.id2)),runs=len(set(v.exp1)|set(v.exp2)),
          max_share=1/w.min()/n,r10=r.quantile(.1),r50=r.median(),r90=r.quantile(.9),mean=r.mean(),peak=r.max(),
          u1=(r<1).sum(),u5=(r<5).sum(),o100=(r>100).sum(),o150=(r>150).sum(),o_phr=(r>=upper).sum(),
          f1=(r<1).mean(),f150=(r>150).mean(),w50=median,w1=weighted(r<1),w5=weighted(r<5),w100=weighted(r>100),
          w150=weighted(r>150),w_phr=weighted(r>=upper),plain_1=v.plain_cdf1.mean(),plain_150=1-v.plain_cdf150.mean())
def stats():
    t=pd.read_csv(HERE/'all.csv.gz')
    upper=spots()
    z=[]
    for dataset,d in t.groupby('sample'):
        for key,sub in region(d).items():
            for radius in ([.25,1,5,10] if dataset=='start' else [1]):
                m=d[sub&(d.r0<=radius)]
                clean=m[m.qc]
                main=clean[clean.drogue_state=='both']
                remove=main[(main.deploy_delay_day1.between(0,1))&(main.deploy_delay_day2.between(0,1))&main.deploy_match]
                subsets=[('main',main),('complete_both',m[m.drogue_state=='both']),
                   ('any',clean),('fma',main[main.fma]),('none',clean[clean.drogue_state=='none']),
                   ('mixed',clean[clean.drogue_state=='mixed']),('change',clean[clean.drogue_state=='change']),
                   ('GPS',main[(main.gps1==1)&(main.gps2==1)]),('Argos',main[(main.gps1==0)&(main.gps2==0)]),
                   ('deploy',main[main.deploy_match]),('fresh',remove),('depth15',main[(main.depth1==15)&(main.depth2==15)]),
                   ('err',main[(main.err1<.5)&(main.err2<.5)]),
                   ('no_21412',main[(main.exp1!=21412)&(main.exp2!=21412)])]
                for tag,v in subsets:
                    z.append(dict(sample=dataset,area=key,limit=radius,subset=tag,available=len(m),complete=m.complete.sum(),**count(v,upper)))
    a=pd.DataFrame(z);a.to_csv(HERE/'summary.csv',index=False,float_format='%.9f')
    b=a.query("limit==1 and (subset=='main' or (area=='SIO' and sample=='start'))")
    print(b[['sample','area','subset','n','groups','runs','r50','w50','u1','o150','w1','w150','o_phr','f150']].round(3).to_string(index=False))
    q=t[(t['sample']=='start')&t.qc&(t.r0<=1)&(t.drogue_state=='both')].copy()
    rows=[]
    for key,loc in region(q).items():
        m=q[loc].copy()
        m['family']=split(m)
        for i,g in m.groupby('family'):
            rows.append(dict(area=key,group=i,date=g.date.min(),lon=g.lon.median(),lat=g.lat.median(),exp=g.exp1.min(),
                    **count(g,upper)))
    pd.DataFrame(rows).to_csv(HERE/'clusters.csv',index=False,float_format='%.8f')
    z=q[q.SIO].copy()
    z['group']=split(z)
    print(z.groupby('group').agg({'id1':'size','exp1':'first','r15':['min','max']}).round(2).to_string())
if __name__=='__main__':stats()
