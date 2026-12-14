"""Matched selection among low-altitude alternatives, held-out forecasts and dense replays."""
from low import *
BINS=[22,26,31,34,37,40,41.5]
NAMES=['22-25.5','26-30.5','31-33.5','34-36.5','37-39.5','40-41']
def tabledata():
    d=pd.concat([pd.read_csv(ROOT/f'low_{hold}.csv.gz',dtype={'hold':str}) for hold in HOLDS],ignore_index=True)
    assert len(d)==126360 and d.duplicated(['family','mode','south','fl','slow','phase','hold']).sum()==0
    d=d[d.flag==0].copy()
    d['band']=pd.cut(d.south,BINS,labels=NAMES,right=False).astype(str)
    d['case']=['L%06d'%i for i in d.index]
    d['initial_mach']=d.mach+d.change.fillna(0.)
    d['loss_abs']=d.bt.fillna(0.).abs()/np.where(d.hold=='0019',62.,29.)+d.bf.fillna(0.).abs()/7.
    d['n_obs']=d.bt.notna().astype(int)+d.bf.notna().astype(int)
    return d
def lowest(d,keys,score='score'):
    return d.loc[d.groupby(keys,observed=True)[score].idxmin()].copy()
def spec(q):
    return make(q.fl,q.phase,q.family,q.slow,q.hold)
def selection(d):
    globalbest=lowest(d,['family','hold']);globalbest['band']='all'
    bandbest=lowest(d,['family','hold','band'])
    return pd.concat([globalbest,bandbest],ignore_index=True)
def summarize(a):
    b=a.query("hold!='none'").groupby(['family','band']).agg(
        square=('loss_hold','sum'),absolute=('loss_abs','sum'),n_obs=('n_obs','sum'),worst=('loss_hold','max'),
        south_min=('south','min'),south_max=('south','max'),boundaries=('boundary','sum'),out_of_table=('clip',lambda v:sum(v>1.e-6)),
        late=('phase',lambda v:sum(v=='late')))
    assert b.n_obs.eq(13).all()
    a0=a.query("hold=='none'").set_index(['family','band'])[['case','south','lon','mode','score','initial_mach','fl','phase','end_mach','turn','slack','clip','boundary']]
    return a0.join(b).reset_index()
def replay(d):
    details=[];paths=[]
    for j,row in d.iterrows():
        h=spec(row)
        info,path=forward_sample(h,row,dt=30.,step=3.)
        details.append(info);paths.append(path)
    a=pd.DataFrame(details)
    print('north-to-south agreement, metres',a.horizontal_max.max(),flush=True)
    for key in ['standard','table','mach2','no_temp','grid','via_range','quadratic']:
        b=pd.concat([fuel.burn(paths[j:j+25],fuel.budget_options()[key]) for j in range(0,len(paths),25)],ignore_index=True)
        a[key]=b.eq_min
        if key=='standard':
            for k in ['gap','outside','min_thrust','max_thrust','max_slope','maxacc','peakfpm','minfpm','required','surplus']:
                a['replay_'+k]=b[k]
    t=d.merge(a,on='case',validate='one_to_one')
    t['score_dense']=t.fit+(t.standard/15.)**2+(t.replay_gap/.01)**2
    t['change_budget']=t.standard-t.slack
    print(t.change_budget.describe().round(3).to_dict(),flush=True)
    traces=pd.concat([path for path,hold in zip(paths,d.hold) if hold=='none'],ignore_index=True)
    return t,traces
def main():
    d=tabledata()
    sel=selection(d)
    m=summarize(sel)
    m.to_csv(ROOT/'slow_windows.csv',index=False,float_format='%.8f')
    sel.to_csv(ROOT/'slow_best.csv',index=False,float_format='%.8f')
    print(m.pivot(index='band',columns='family',values='square').round(2),flush=True)
    # Revisit best of every latitude for full data, and first three per held band
    a=lowest(d[d.hold=='none'],['family','south'])
    b=d[d.hold!='none'].sort_values('score').groupby(['family','hold','band']).head(3)
    t=pd.concat([a,b]).drop_duplicates('case')
    assert set(sel.case).issubset(t.case)
    u,v=replay(t)
    u.to_csv(ROOT/'slow_replay.csv',index=False,float_format='%.8f')
    v.to_csv(ROOT/'slow_tracks.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    q=selection(u.assign(proxy=u.score,score=u.score_dense))
    summarize(q).to_csv(ROOT/'slow_dense.csv',index=False,float_format='%.8f')
    print('n',len(t),'reselected',(q.case!=sel.case).sum(),flush=True)
    assert u.horizontal_max.max()<100.
    print(summarize(q).pivot(index='band',columns='family',values='square').round(2))
if __name__=='__main__':main()
