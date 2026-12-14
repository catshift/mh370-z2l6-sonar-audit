"""Nested selection of adjustment times and navigation law, with complete windows withheld."""
from early_grid import *
HOLDS=['none','C1']+EVENTS
FLEX=['base']+[t+str(i) for t in ('angle','speed','both') for i in range(5)]
def design(scenario,hold,kind):
    c=replace(cases()[kind],hold='none' if hold=='C1' else hold)
    n=replace(baseline('shift').n,c=c,c1=0. if hold=='C1' else 7.)
    if scenario=='straight':n=replace(n,side=0.)
    if scenario=='withT':n=replace(n,readings='plusT')
    if scenario=='broad':n=replace(n,c=replace(c,bfo_scale=12.),r_hz=12.,c1=12. if hold!='C1' else 0.)
    if scenario=='high':n=replace(n,c=replace(c,fl=390.))
    return Early(n)
def grid():
    data=[]
    st=time.time()
    cache=CACHE/'predict';cache.mkdir(exist_ok=True)
    src=digest()+hashlib.sha256((ROOT/'early.py').read_bytes()).hexdigest()
    for sc in ['shift','straight','withT','broad','high']:
        for hold in HOLDS:
            for kind in FLEX:
                spec=design(sc,hold,kind)
                digest_key=hashlib.sha256((src+str(spec)+'v2').encode()).hexdigest()[:16]
                file=cache/(digest_key+'.csv')
                if not file.exists():
                    a=best(solveearly(spec,lat=[25.,30.,34.,36.,38.,40.],seeds=3,iterations=23))
                    a.to_csv(file.with_suffix('.tmp'),index=False)
                    file.with_suffix('.tmp').replace(file)
                q=pd.read_csv(file).copy()
                q['test_bt']=q['delay_'+hold] if hold in EVENTS and hold!='2314' else np.nan
                q['test_bf']=q.call1 if hold=='C1' else q['hz_'+hold] if hold in EVENTS and hold!='0019' else np.nan
                q['z_time']=q.test_bt/(62. if hold=='0019' else 29.)
                # Always in common 7Hz units for comparing forecasts, even with loose training.
                q['z_freq']=q.test_bf/7.
                q['loss2']=q.z_time.fillna(0.)**2+q.z_freq.fillna(0.)**2
                q['loss1']=q.z_time.fillna(0.).abs()+q.z_freq.fillna(0.).abs()
                q['n_obs']=q.test_bt.notna().astype(int)+q.test_bf.notna().astype(int)
                q['rule']=kind;q['family']=kind.rstrip('01234')
                q['scenario']=sc;q['hold']=hold
                data.append(q)
            print(sc,hold,len(data),round(time.time()-st,1),flush=True)
    a=pd.concat(data,ignore_index=True)
    a.to_csv(ROOT/'predict_full.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    return a
def select(q):
    # 'chosen' retunes the time and control type without seeing the test.
    out=[]
    for convention,pre in [('all',q),('geodesic',q[q['mode']=='geodesic'])]:
        for group in ['base','angle','speed','both','angle1','chosen']:
            a=pre if group=='chosen' else pre[pre.rule==group] if group=='angle1' else pre[pre.family==group]
            b=best(a,('scenario','hold')).copy()
            b['convention']=convention;b['selection']=group
            out.append(b)
    fields='scenario hold convention selection rule mode south lon mach angle turn change detour kt az tm utc score test_bt test_bf z_time z_freq loss2 loss1 n_obs near boundary bound_t'.split()
    d=pd.concat(out,ignore_index=True)[fields].sort_values(['scenario','convention','selection','hold'])
    assert len(d)==5*len(HOLDS)*12 and d.n_obs.sum()==5*12*13
    d.to_csv(ROOT/'predict_selection.csv',index=False,float_format='%.6f')
    v=d[d.hold!='none'].copy()
    v['bt2']=v.z_time**2;v['bf2']=v.z_freq**2
    a=v.groupby(['scenario','convention','selection'])
    u=a[['n_obs','loss2','loss1','bt2','bf2']].sum()
    u['rms']=np.sqrt(u.loss2/u.n_obs);u['mae']=u.loss1/u.n_obs
    u['min_south']=a.south.min();u['max_south']=a.south.max()
    u['worst']=a.loss2.max();u['bound']=a.boundary.sum()
    u['modes']=a['mode'].nunique();u['rules']=a.rule.nunique()
    u.to_csv(ROOT/'predict_scores.csv',float_format='%.6f')
    print(u.loc[('shift','all')].round(2).to_string())
    return d
if __name__=='__main__':select(grid())
