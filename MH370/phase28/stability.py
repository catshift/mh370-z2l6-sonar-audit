"""Sensitivity tests, working inward from the optical condition. Equal weights only within an objective."""
from onward import *
import time
from dataclasses import asdict
def tests():
    cases=[('base',{}),('peak',{'source':'peak'}),('south',{'source':'south'}),('TAS',{'style':'tas'}),
        ('high_M',{'vmax':.87}),('low_end',{'h':0.}),('level_end',{'h':-1.}),
        ('lrc_shape',{'schedule':-.035}),('ramp',{'drift':.06}),
        ('ncep',{'met':1}),('ncep_wind',{'met':2}),('ncep_temp',{'met':3}),
        ('bias_5',{'bias':5.}),('bias_-5',{'bias':-5.}),('timing_20',{'timing':20.}),('timing_-20',{'timing':-20.})]
    cases.extend([('last_'+str(r),{'ratio':r}) for r in [.75,.85,.9,.95,1.05]])
    for key,amount in [('wind',.2),('east',3.),('north',3.),('temp',2.)]:
        for s in [-1.,1.]:cases.append((f'{key}_{s:g}',{key:getattr(Trial(),key)+amount*s}))
    for j in range(0,360,45):cases.append((f'disp_{j}',dict(miss=1.,bearing=j)))
    for stamp in [2010,2110,2210,2255,2340]:
        t=(stamp//100-18)*3600+stamp%100*60
        cases.append((f'change_{stamp}',dict(pivot=t)))
        cases.append((f'ramp_{stamp}',dict(pivot=t,drift=.05)))
    return cases
def check(a):
    # Verify geometric consistency for all 186 solutions and cross-check the forward solver at a 15 s step.
    q=a[(a.fixed==186.)&(a['mode']=='track')].copy()
    ll=point(q.x,q.y,q.angle,-q.south)
    q['rhumb_m']=km(np.column_stack([q.lon,-q.south]),np.column_stack([ll,-q.south]))*1000.
    print('maximum discrepancy from constant true track on zero-height ellipsoid (m)',q.rhumb_m.max())
    save(q[['style','fit','schedule','fl','fixed','angle','mach','lon','south','rhumb_m']],'crosscheck.csv')
    data=[]
    for fixed in [0.,186.]:
        for c0 in [Trial(),Trial(fit='all'),Trial(fit='all',schedule=-.035)]:
            c=replace(c0,fixed=fixed)
            f=solve(c,modes=['track'] if fixed else tuple(NAMES),step=15.,seeds=6,iters=28)
            ref=a[(a.fixed==fixed)&(a.fit==c.fit)&(a['style']==c.style)&(a.schedule==c.schedule)]
            h=f.merge(ref,on=['mode','fl'],suffixes=['','_ref'],validate='one_to_one')
            h['diff_score']=h.score-h.score_ref
            h['diff_km']=km(h[['lon','south']].to_numpy(),h[['lon_ref','south_ref']].to_numpy())
            data.append(h[['style','fixed','fit','mode','fl','schedule','score','diff_score','diff_km','spread','flag']])
    g=pd.concat(data)
    save(g,'convergence.csv')
    print('sensitivity to step & six starts',g[['diff_score','diff_km']].abs().quantile([.5,.95,1.]))
def make():
    check(pd.read_csv(WORK/'forward.csv.gz'))
    rows=[]
    for i,(label,kw) in enumerate(tests()):
        c=Trial(fit='all',**kw)
        levels=LEVELS[(LEVELS<=400)&((LEVELS>=310) if c.met else True)]
        modes=['track','geodesic'] if not c.pivot else ['track','geodesic','heading','magtrack','magheading']
        if i%10==0:print(label,flush=True)
        b=solve(c,levels=levels,modes=modes,seeds=5).assign(scenario=label)
        rows.append(b)
    out=pd.concat(rows,ignore_index=True).sort_values(['flag','score'])
    save(pd.DataFrame([dict(scenario=k,**asdict(Trial(fit='all',**d))) for k,d in tests()]),'tests.csv')
    save(out,'robust.csv.gz')
    a=out.drop_duplicates(['scenario','mode'])
    save(a,'best_robust.csv')
    show='base peak south high_M low_end level_end lrc_shape ramp ncep last_0.85 change_2110 ramp_2110'.split()
    print(a.query("mode=='track' and scenario in @show")[['scenario','south','lon','angle','mach','turn','dm','fl','score','dt0019','df2314','bound']].round(4).to_string(index=False))
    print(a.query("mode=='track' and pivot==0 and scenario!='south'")[['south','lon','score']].describe().round(3))
if __name__=='__main__':make()
