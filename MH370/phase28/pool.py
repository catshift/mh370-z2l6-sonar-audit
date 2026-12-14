"""Compare every offshore component, same geolocation procedure, western bounds and objective."""
from onward import *
import time
def inputs():
    z=pd.read_csv(WORK.parent/'phase18'/'regional.csv').query('threshold==.4').copy()
    z=pd.concat([pd.DataFrame([dict(component=0,x=orb.L0[0],y=orb.L0[1],peak=z.loc[z.component==108,'peak'].iloc[0],
        snr=z.loc[z.component==108,'snr'].iloc[0],good=True,excess=z.loc[z.component==108,'excess'].iloc[0])]),z])
    z=z[['component','x','y','peak','snr','excess','good']].rename(columns={'x':'sea_x','y':'sea_y'})
    q=[]
    for r in z.itertuples(index=False):
        base=(r.sea_x,r.sea_y)
        t=U+op.scan(*base)
        for fl in LEVELS:
            x,y=airborne(base,fl,t)
            d=km([x,y],n.REF['GA_line'])
            direct=d*1000/K/(t-R0)
            q.append(dict(**r._asdict(),fl=fl,x=x,y=y,t=t,direct=direct,idx=0))
    a=pd.DataFrame(q)
    save(a,'points.csv.gz')
    return a
def evaluate(a,c,steps=75.,seeds=3):
    z=pd.concat([a.assign(seed=u) for u in range(seeds)],ignore_index=True)
    v=solve(c,selected=z,iters=18,step=steps,jobs=6)
    k=['component','fl']
    v['seed_gap']=v.groupby(k).score.transform('max')-v.groupby(k).score.transform('min')
    b=v.sort_values(['flag','score']).drop_duplicates(k)
    return b
def run():
    a=inputs()
    t=time.monotonic()
    rows=[]
    for this in ['time5','all']:
        for style in ['mach','tas']:
            c=Trial(fit=this,style=style,amin=180.,amax=190.)
            v=evaluate(a,c)
            rows.append(v)
            y=v.drop_duplicates('component').sort_values('score')
            print(this,style,'seconds',round(time.monotonic()-t,1),'top',flush=True)
            print(y[['component','peak','snr','fl','angle','mach','south','lon','direct','score','total','dt0019']].head(6).round(3).to_string(index=False),flush=True)
    q=pd.concat(rows,ignore_index=True)
    keep='component sea_x sea_y peak snr excess good fl fit style seed angle mach south lon direct score total sc5 sc6 sf6 dt1941 dt2041 dt2141 dt2241 dt0011 dt0019 df2314 max_m min_m bound flag seed_gap'.split()
    save(q[keep],'pool.csv.gz')
    save(q[keep].drop_duplicates(['fit','style','component']),'candidates.csv')
    # Verify derivative-step stability against a fine five-start run including all plausible T and score leaders.
    k=q[q.score<=30].component.unique()
    detail=[]
    for (fit,style),g in q[q.component.isin(k)].groupby(['fit','style']):
        w=evaluate(a[a.component.isin(k)],Trial(fit=fit,style=style,amin=180.,amax=190.),25.,5)
        x=w.drop_duplicates('component').copy()
        ref=g.drop_duplicates('component').set_index('component').loc[x.component]
        x['score_delta']=x.score.to_numpy()-ref.score.to_numpy()
        x['distance_delta']=km(x[['lon','south']].to_numpy(),ref[['lon','south']].to_numpy())
        detail.append(x)
    v=pd.concat(detail,ignore_index=True)
    print('QA',v.component.nunique(),abs(v.score_delta).max(),v.distance_delta.max())
    save(v[keep+['score_delta','distance_delta']],'pool_check.csv')
if __name__=='__main__':run()
