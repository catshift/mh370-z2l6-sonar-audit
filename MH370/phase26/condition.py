"""Exploratory visibility and same-night surroundings. No new trials or goodness cutoffs."""
from season import *
from scipy.stats import binomtest
def run():
    a=pd.read_csv(HERE/'nights.csv').query('usable').copy()
    d=pd.read_csv(HERE/'observed.csv')
    for r in (2,5,10,22):
        s=d.query('radius==@r').set_index('delta')
        k='outer'+str(r)
        a[k]=a.delta.map(s.strong)-a.strong
        a.loc[a.delta.map(s.coverage)<.8,k]=np.nan
    print(len(a),a.strong.sum(),a.strong.max())
    rows=[]
    for endpoint in ['strong','clear','peaks','outer2','outer5','outer10','outer22']:
        b=a.dropna(subset=[endpoint]).copy()
        b['test']=b.mar_apr
        b['hit']=(b[endpoint]>0).astype(int)
        b['clear_prop']=b.clear_fraction/b.coverage
        b['surroundings']=(b.outer22>0).astype(int)
        for dim in ['unity','year','track','surroundings']:
            b['unity']=1
            u=b if dim!='surroundings' else b.dropna(subset=['outer22'])
            for strata in (1,4,8,12):
                if dim=='surroundings' and endpoint.startswith('outer'):continue
                w=u.copy()
                w['bin']=pd.qcut(w.clear_prop,strata,labels=False,duplicates='drop')
                groups=[dim,'bin']
                # Number expected if exchangeable within a visible-fraction quantile and stratum.
                exp=0.;n_inform=0
                for _,x in w.groupby(groups):
                    exp+=x.hit.mean()*x.test.sum()
                    if x.test.nunique()>1 and x.hit.nunique()>1:n_inform+=len(x)
                p=w[w.test];q=w[~w.test]
                v=binomtest(int(p.hit.sum()),len(p)).proportion_ci()
                rows.append(dict(endpoint=endpoint,group=dim,strata=strata,k=p.hit.sum(),n=len(p),
                    lower95=v.low,upper95=v.high,other_k=q.hit.sum(),other_n=len(q),
                    observed_minus_expected=p.hit.sum()-exp,n_inform=n_inform,upper_p=stratified(w,groups)))
    t=pd.DataFrame(rows)
    t.to_csv(HERE/'visibility.csv',index=False,float_format='%.9g')
    print(t.query("group=='unity' and strata in [1,8]").round(4).to_string(index=False))
    print(t.query("endpoint=='strong'").pivot(index='group',columns='strata',values='upper_p').round(4))
    # Report the number of years contributing at least one occurrence.
    s=a.groupby(['year','mar_apr']).agg(n=('delta','size'),strong=('strong',lambda x:int((x>0).sum())),clear=('clear',lambda x:int((x>0).sum())),visible=('clear_fraction','mean'))
    s.to_csv(HERE/'windows.csv',float_format='%.9g')
    print(s.xs(True,level=1).round(3))
if __name__=='__main__':run()
