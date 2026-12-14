"""Paired null and power diagnostics. No correction for model classes chosen outside this experiment."""
from experiment import *
from scipy.stats import binomtest
def main():
    a=pd.read_csv(OUTDIR/'draws.csv.gz')
    u=a.query('id==0')
    assert len(u)==4 and np.ptp(u.gain)<1.e-9
    obs=u.iloc[0]
    checks=pd.read_csv(OUTDIR/'validation.csv')
    print('observed coarse, fine',obs.gain,checks.query('id==0').gain.iloc[0])
    v=a.query('id>0').copy()
    rows=[];q=[]
    for (label,err),b in v.groupby(['truth','error']):
        assert len(b)==N and b.id.nunique()==N
        for name,select in [('gain',b.gain>=obs.gain),('p2110',b['pivot']==2110),('gain2110',(b['pivot']==2110)&(b.gain>=obs.gain)),
                ('jump',b.jump>=obs.jump),('shift',b['shift']>=obs['shift']),('turn',abs(b.turn)>=abs(obs.turn)),
                ('over300',b.jump>=300),('over100',b.jump>=100),('gain_lo',b.gain>=obs.gain-.05),
                ('gain_hi',b.gain>=obs.gain+.05),('north',b.south<35.5),
                ('northern_strong',(b.south<35.5)&(b.gain>=obs.gain)),('wrong100',b.km_error>100),
                ('straight_wrong100',b.null_error>100)]:
            x=int(select.sum())
            iv=binomtest(x,N).proportion_ci()
            rows.append(dict(truth=label,error=err,metric=name,hits=x,n=N,rate=x/N,p_adj=(x+1)/(N+1),
                        lower=iv.low,upper=iv.high))
        for name in ['gain','turn','jump','km_error','null_error','null_south','south','null_score','score']:
            q.append(dict(truth=label,error=err,metric=name,observed=obs[name] if 'error' not in name else np.nan,
                    **{f'q{r}':b[name].quantile(r*.01) for r in [1,5,10,25,50,75,90,95,99]}))
    r=pd.DataFrame(rows)
    put(r,'rates.csv');put(pd.DataFrame(q),'quantiles.csv')
    print(r.query("metric in ['gain','jump','over300','p2110','wrong100']").round(4).to_string(index=False))
    b=v.groupby(['truth','error','pivot']).agg(n=('id','size'),median_s=('south','median'),typical_gain=('gain','median')).reset_index()
    put(b,'selection.csv')
    print('model-selection validation')
    print((checks.wrong).sum(),len(checks),abs(checks['diff']).max())
    print('simulations changing side of common threshold',((checks.id>0)&((checks.gain>=obs.gain)!=(checks.coarse>=obs.gain))).sum())
if __name__=='__main__':main()
