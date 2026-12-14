"""Prespecified geographic, timing and shell-chronology splits for the two Monte Carlo samples."""
from sweep import PRIMARY,TESTS
from reunion import *
def bands(z):
    z=z.copy()
    z['band']=np.select([z.south<33,z.south<37],['26-32','33-36'],default='37-40')
    z['integral']=np.isclose(z.south,z.south.round())
    z['primary']=z.model.isin(PRIMARY)
    return z
def subsets(a):
    for family,cond in [('all',a.index==a.index),('primary',a.primary),('others',~a.primary)]:
        for integral in (0,1):
            sub=a[cond&(a.integral|(integral==0))]
            yield family,integral,sub
def group_stats(tag):
    d=bands(pd.read_csv(HOME/f'reunion_{tag}.csv'))
    ground=bands(pd.read_csv(HOME/f'ground_{tag}.csv.gz'))
    q=bands(pd.read_csv(HOME/f'shell_{tag}.csv.gz').query('tag=="shore"'))
    assert (q.code==4).all()
    assert not q.duplicated(['model','key']).any()
    groups=[]
    for family,integral,a in subsets(d):
        for b,z in a.groupby('band'):
            g=ground[ground.model.isin(z.model)&ground.south.isin(z.south)]
            vals=dict(run=tag,models=family,integral=integral,band=b,n=int(z.n.sum()))
            for scale,r in [('land',np.inf),('ref15',15),('ref25',25)]:
                for w in [0,7,20,90]:
                    col=scale+('' if not w else ('_' if scale!='land' else '')+str(w))
                    count=int(z[col].sum())
                    assert count==((g.km<=r)&((g.lag<=w)|(w==0))).sum()
                    vals[col]=count
            for col in ['ne20','pass50','pass150','near50_20','near150_20','aus','exit','mad','maur','wet']:vals[col]=int(z[col].sum())
            groups.append(vals)
    counts=[]
    for family,integral,a in subsets(q):
        for b,z in a.groupby('band'):
            for dist in (15,25,150):
                for w in [7,20,80]:
                    r=z[(z.lag<=w)&(z.km<=dist)]
                    f=pd.DataFrame({'joint':r[['archive155','archive49']].max(axis=1,skipna=False)},index=r.index)
                    for key in ['archive155','archive49','G1_S9','G1_empirical','G1_fast','G1_linear154','G3_S9','G3_empirical','G4_S9','G4_empirical']:
                        f[key]=r[key]
                    f['G134_S9']=r[['G1_S9','G3_S9','G4_S9']].max(axis=1,skipna=False)
                    f['G134_empirical']=r[['G1_empirical','G3_empirical','G4_empirical']].max(axis=1,skipna=False)
                    f['joint_G1_S9']=f[['joint','G1_S9']].max(axis=1,skipna=False)
                    for key,series in f.items():
                        vals=dict(run=tag,models=family,integral=integral,band=b,days=w,km=dist,age=key,
                            total=len(series),finite=series.count(),minimum=series.min(),median=series.median())
                        for threshold in [.8,1.,1.2,1.5]:vals[f'lt{int(threshold*10):02d}']=(series<threshold).sum()
                        counts.append(vals)
    return pd.DataFrame(groups),pd.DataFrame(counts)
def parallel(tag):
    f=bands(pd.read_csv(HOME/f'nested_shell_{tag}.csv.gz'))
    q=bands(pd.read_csv(HOME/f'shell_{tag}.csv.gz').query('tag=="shore" and lag<=20 and km<=15'))
    q['tag']='recorded'
    m=pd.concat([f,q],ignore_index=True)
    m['joint']=(m.archive155<1)&(m.archive49<1)
    links=['model','south','key']
    selected=m.loc[m.joint].copy()
    selected['run']=tag
    n=pd.read_csv(HOME/f'nested_hits_{tag}.csv.gz')
    selected=selected.merge(n,on=links,how='left',validate='m:1')
    selected=selected[['run','tag',*links,'xstart','ystart','x','y','lag','km','archive155','archive49','G1_S9','G3_S9','G4_S9',
                        'x447','y447','recorded_code','recorded_t','recorded_km','coarse_code','coarse_t','coarse_km','fine_code','fine_t','fine_km']]
    return selected
def report():
    a,b=zip(*(group_stats(tag) for tag in ['main','repeat']))
    r=pd.concat(a,ignore_index=True)
    s=pd.concat(b,ignore_index=True)
    r.to_csv(HOME/'origin_tests.csv',index=False)
    s.to_csv(HOME/'shell_tests.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    q=pd.concat([parallel(tag) for tag in ['main','repeat']],ignore_index=True)
    q.to_csv(HOME/'qualifying.csv',index=False,float_format='%.7f')
    u=r.query('run=="repeat" and models=="primary"')
    print(u[['band','integral','n','land','land90','land20','land7','ref15_20','ref15_7','near50_20','aus']].to_string(index=False))
    v=s.query('run=="repeat" and models=="primary" and integral==0 and days==20 and km==15')
    print(v.groupby('age')[['total','finite','lt08','lt10','lt12','lt15']].sum().to_string())
    print(v.query('age=="joint"')[['band','total','finite','lt08','lt10','lt12','lt15']].to_string(index=False))
    assert not set(q[q.tag=='coarse'].key).intersection(q[q.tag=='fine'].key)
    if (HOME/'sensitivity.csv').exists():sensitivity()
def sensitivity():
    a=bands(pd.read_csv(HOME/'sensitivity.csv'))
    cols=['n','land','land90','land20','land7','ref15_20','ref15_7','ref25_20','pass50','near50_20','near150_20','aus','exit']
    q=a.groupby(['case','band'],as_index=False)[cols].sum()
    q.to_csv(HOME/'sensitivity_bands.csv',index=False)
    print(q.groupby('case')[['land','land20','ref15_20','ref15_7','near50_20']].sum().loc[list(TESTS)].to_string())
if __name__=='__main__':report()
