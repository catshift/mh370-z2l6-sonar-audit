"""Night as the unit. Exact conditional count distribution given the stratum margins."""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import hypergeom,fisher_exact
HERE=Path(__file__).resolve().parent
def stratified(x,groups):
    dist=np.ones(1)
    for _,g in x.groupby(groups):
        h=np.arange(int(g.hit.sum())+1)
        d=hypergeom.pmf(h,len(g),int(g.hit.sum()),int(g.test.sum()))
        assert abs(d.sum()-1)<1.e-8
        dist=np.convolve(dist,d)
    return dist[int(x[x.test].hit.sum()):].sum()
def compare(a,r,field,months,ctrl='other',look='all',year=0):
    q=a[(a.coverage>=.8)&(a.radius==r)].copy()
    if look!='all':q=q[q.view==look]
    if year:q=q[q.year!=year]
    if ctrl=='SepOct':q=q[q.month.isin([*months,9,10])]
    q['hit']=(q[field]>0).astype(int)
    q['test']=q.month.isin(months)
    l=q[q.test];b=q[~q.test]
    assert len(l) and len(b)
    u=int(l.hit.sum());v=int(b.hit.sum())
    t=[[u,len(l)-u],[v,len(b)-v]]
    return dict(radius=r,criterion=field,compare=ctrl,view=look,omit=year,
        hits=u,n=len(l),other_hits=v,other_n=len(b),delta_rate=u/len(l)-v/len(b),
        p_greater=fisher_exact(t,alternative='greater').pvalue,
        p_two=fisher_exact(t).pvalue,by_year_track=stratified(q,['year','track']),
        by_year_view=stratified(q,['year','view']),clear=l.clear_fraction.mean(),other_clear=b.clear_fraction.mean())
def run():
    p=pd.read_csv(HERE/'predicted.csv')
    d=pd.to_datetime(p.estimate,format='ISO8601')
    p['year']=d.dt.year
    p['month']=d.dt.month
    p['view']=np.where(p.az>180,'west','east')
    p['track']=p.delta%16
    p['mar_apr']=p.month.isin([3,4])
    a=pd.read_csv(HERE/'observed.csv').merge(p,on='delta',validate='many_to_one')
    u=p.merge(pd.read_csv(HERE/'quality.csv'),on='delta',how='left',validate='one_to_one')
    u=u.merge(a[a.radius==1][['delta','coverage','hits','peaks','strong','clear','contrast','clear_fraction']],on='delta',how='left',validate='one_to_one')
    assert np.all(u.coverage.fillna(0)<=u.upper1.fillna(0)+1e-8)
    assert not ((u.upper1>=.8)&u.coverage.isna()).any()
    u['usable']=u.coverage>=.8
    u.to_csv(HERE/'nights.csv',index=False,float_format='%.10g')
    cols=['year','mar_apr','view']
    v=u.assign(available=u.id.notna(),positive=(u.usable&(u.strong>0)))
    v=v.groupby(cols,as_index=False).agg(n=('delta','size'),available=('available','sum'),usable=('usable','sum'),positive=('positive','sum'))
    v.to_csv(HERE/'by_year.csv',index=False)
    print(v.groupby(['mar_apr','view'])[['n','available','usable','positive']].sum())
    out=[]
    for r in [1,2,5,10,22]:
        for field in ['strong','hits','peaks','clear','contrast']:
            for ctrl in ['other','SepOct']:
                for view in ['all','east','west']:
                    out.append(compare(a,r,field,[3,4],ctrl,view))
    for y in sorted(a.year.unique()):out.append(compare(a,1,'strong',[3,4],year=y))
    t=pd.DataFrame(out)
    print(t.query("(radius==1 and criterion=='strong') or (view=='all' and compare=='other' and (radius==1 or criterion=='strong'))").round(4).to_string(index=False))
    t.to_csv(HERE/'tests.csv',index=False,float_format='%.10g')
if __name__=='__main__':run()
