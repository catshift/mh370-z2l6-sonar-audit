"""Conditional frame composition and in-frame concentration. No identification or crash probability."""
from registration import *
from scipy.special import xlogy
from itertools import product
def read():
    p=pd.concat([pd.read_csv(ROOT/k) for k in ['replica.csv.gz','balanced.csv.gz']],ignore_index=True)
    cols=[f'f{i}{e}' for e in ('','_r5_2','_r5_5','_r5_10') for i in (1,2,3,4)]
    main=p[p.model.isin(['passive','wind12','wind30'])]
    a=main.groupby(['field','site'],as_index=False)[['n',*cols]].sum()
    assert (a.n==300000).all()
    return a
def sites():
    o=objects()
    c=pd.read_csv(ROOT/'clusters.csv')
    def counts(r):return r.groupby('scene').size().reindex([1,2,3,4],fill_value=0).to_numpy()
    sizes=[counts(o[o.rating==5]),counts(c.query('level==5 and km==1')),counts(c.query('level==5 and km==5'))]
    pts=[]
    for j,g in patches().items():
        a=o[(o.scene==j)&(o.rating==5)]
        record=dict(scene=j,sqkm=g.area,low=len(o[(o.scene==j)&(o.rating<=3)]),
                    raw=sizes[0][j-1],one=sizes[1][j-1],five=sizes[2][j-1])
        for radius in (2,5,10):
            circles=[sh.Point(*xy(z.lon,z.lat)).buffer(radius,quad_segs=96) for z in a.itertuples()]
            area=sh.intersection(g,sh.union_all(circles)).area if circles else 0.
            record[f'near{radius}']=area
            record[f'fraction{radius}']=area/g.area
        pts.append(record)
    d=pd.DataFrame(pts).sort_values('scene')
    assert (d.raw==[1,0,2,9]).all()
    d.to_csv(ROOT/'scene_areas.csv',index=False,float_format='%.8f')
    return d
def tests():
    p=sites()
    u=read()
    use=u[u.field.isin(['B15','B16','march','B23','HY53','HY91','DM','NRT','all'])].reset_index(drop=True)
    m=use[['f1','f2','f3','f4']].to_numpy()
    modes={'equal':[1,1,1,1],'lessNE':[1,1,1,.5],'moreNE':[.5,.5,.5,1]}
    rows=[]
    for label,visibility,bg,mix in product(['raw','one','five'],modes,['area','low'],[0.,.25,.5,.9,1.]):
        y=p[label].to_numpy()
        w=np.array(modes[visibility])
        # Low-rated counts are already modulated by visibility, unlike area.
        base=p.sqkm.to_numpy()*w if bg=='area' else p.low.to_numpy()
        b=base/base.sum()
        scores=m*w[None]
        v=scores/np.maximum(scores.sum(axis=1)[:,None],1.e-10)
        supported=(m.sum(axis=1)>=300)
        prob=mix*v+(1-mix)*b
        s=xlogy(y[None],prob).sum(axis=1)-xlogy(y,b).sum()
        missing=((m==0)&(y[None]>0)).sum(1)
        a=use[['site','field']].assign(merge=label,visibility=visibility,bg=bg,mix=mix,hit=m.sum(axis=1),
             n=int(y.sum()),missing=missing,support=supported,score=np.where(supported,s,np.nan))
        rows.append(a)
    df=pd.concat(rows,ignore_index=True)
    assert (df.query('support and mix==0').score.abs().max()<1e-10)
    assert np.array_equal(np.isneginf(df.score),df.support&(df.mix==1)&(df.missing>0))
    df.to_csv(ROOT/'frame_fit.csv.gz',index=False,float_format='%.9g',compression=dict(method='gzip',mtime=0))
    near=[]
    for i,radius in product([1,3,4],[2,5,10]):
        total=use[f'f{i}'];matched=use[f'f{i}_r5_{radius}']
        area=p[f'fraction{radius}'].iloc[i-1]
        observed=matched/total.replace(0,np.nan)
        near.append(use[['field','site']].assign(scene=i,radius=radius,observed=observed,uniform=area,total=total,matched=matched,
                        ratio=observed/area,adequate=total>=300))
    q=pd.concat(near,ignore_index=True)
    q.to_csv(ROOT/'in_frame.csv',index=False,float_format='%.9g')
    d=df.query('support and field!="all"').copy()
    d['wins']=d.score>1e-10
    d['full']=np.isfinite(d.score)
    g=d.groupby(['site','merge','visibility','bg','mix'],as_index=False).agg(fields=('field','size'),
         full=('full','sum'),better=('wins','sum'),worst=('score','min'),median=('score','median'),best=('score','max'))
    g.to_csv(ROOT/'frame_sensitivity.csv.gz',index=False,float_format='%.8g',compression=dict(method='gzip',mtime=0))
    print(p.round(3).to_string(index=False))
    print(g[(g.site.isin(['east1','west1a','west1b','G2136','G2009','G1887','G2333']))&(g.bg=='area')&(g.visibility=='equal')&(g.mix==.5)][['site','merge','fields','better','worst','median','best']].round(2).to_string(index=False))
if __name__=='__main__':tests()
