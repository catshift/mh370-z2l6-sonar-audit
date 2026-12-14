"""Blocked temporal forecasts, with selection and within-score spread."""
from block import *
def read_all():
    rows=[]
    for lab in SCENES:
        d=pd.read_csv(ROOT/f'block_{lab}.csv.gz')
        assert d.hold.eq(lab).all() and len(d)==14040
        a=losses(d.copy(),GROUP[lab.removeprefix('off_')])
        assert np.max(abs(d.loss_hold-a.loss_hold))<.0002
        rows.append(d)
    d=pd.concat(rows,ignore_index=True)
    assert d.duplicated(['family','mode','south','fl','slow','phase','hold']).sum()==0
    print('flag',d.flag.value_counts())
    return d[d.flag==0].copy()
def window(pred):
    pred=pred[pred.hold.isin(('a','b','c','d','all'))].copy()
    pred.loc[pred.hold=='all','hold']='none'
    q=summarize(pred)
    v=pred.pivot(index=['family','band'],columns='hold',values='loss_hold')
    return q.join(v[['a','b','c','d']],on=['family','band'])
def pooled(d):
    p=lowest(d,['hold']);p['band']='all'
    g=lowest(d,['hold','band'])
    q=pd.concat([p,g],ignore_index=True)
    q['selected_family']=q.family
    q['family']='pooled'
    return q
def alternative(d):
    rows=[]
    for key,a in d[d.hold!='all'].groupby(['family','hold']):
        for b in ['all']+NAMES:
            u=a if b=='all' else a[a.band==b]
            u=u.sort_values('score')
            for cut in [.1,.5,1.,2.]:
                z=u[u.score<=u.score.iloc[0]+cut]
                x=z.loss_hold.quantile([0.,.1,.5,.9,1.]).values
                rows.append(dict(family=key[0],hold=key[1],band=b,cut=cut,n=len(z),
                   first=u.loss_hold.iloc[0],min=x[0],p10=x[1],p50=x[2],p90=x[3],max=x[4],
                   n_obs=z.n_obs.iloc[0],low=z.south.min(),high=z.south.max(),boundary=z.boundary.mean()))
    return pd.DataFrame(rows)
def run():
    d=read_all()
    a=selection(d)
    a['selected_family']=a.family
    a=pd.concat([a,pooled(d)],ignore_index=True)
    assert len(a)==252
    a.to_csv(ROOT/'block_best.csv',index=False,float_format='%.8f')
    pred=window(a)
    old=pd.read_csv(ROOT/'slow_windows.csv')
    cols=['family','band']
    q=pred.merge(old[cols+['score','south','square']],on=cols,how='left',suffixes=('','_prior'))
    q.to_csv(ROOT/'block_windows.csv',index=False,float_format='%.8f')
    print(q.pivot(index='band',columns='family',values='square').round(2))
    print(q.query("family=='both1'")[['band','south','score','square','a','b','c','d','boundaries','square_prior']].round(2).to_string(index=False))
    b=a[a.hold.str.contains('from')]
    print(b.query("family=='both1'").pivot(index='band',columns='hold',values='loss_hold').round(2))
    spread=alternative(d)
    spread.to_csv(ROOT/'block_spread.csv',index=False,float_format='%.7f')
    print('cut=1',spread.query("family=='both1' and cut==1 and hold in ['a','b','c','d']").groupby('band')[['first','p10','p50','p90']].sum().round(2))
    print(q.score.sub(q.score_prior).abs().max())
if __name__=='__main__':run()
