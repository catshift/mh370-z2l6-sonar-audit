"""Independent compact-table analysis for ROLL_PLAN.md. Only fitted score selects.
The many overlapping intervals and forecasting schemes are not independent trials.
"""
import numpy as np,pandas as pd
from pathlib import Path
from itertools import product
ROOT=Path(__file__).resolve().parent
CLK=[2010,2110,2210,2255,2340]
FAMILY=['angle1','both1']
BLOCK=['a','b','c','d']
CHAIN=['from22','from23','d','last']
WORDS=['all',*BLOCK,'from22','from23','last']
BINS=[(22.,25.5),(26.,30.5),(31.,33.5),(34.,36.5),(37.,39.5),(40.,41.)]
def cfg():
    yield 'all',22.,41.
    for x,y in BINS:yield 'band',x,y
    for s in np.arange(22.,38.51,.5):yield 'slide',s,s+2.5
def read():
    a=[]
    for w in WORDS:
        d=pd.read_csv(ROOT/f'roll_{w}.csv.gz')
        assert d.hold.eq(w).all() and d.flag.eq(0).all() and len(d)==46800
        if w!='last':
            b=pd.read_csv(ROOT/f'block_{w}.csv.gz')
            q=b[b.family.isin(FAMILY)].reset_index(drop=True)
            cols=['score','fit','south','loss_hold','lon']
            assert np.allclose(q[cols].values,d.loc[d.stamp==2110,cols].values,rtol=0,atol=1.e-7)
        a.append(d)
    d=pd.concat(a,ignore_index=True)
    assert len(d)==374400 and d.case.is_unique
    assert not d.duplicated(['family','stamp','hold','slow','phase','mode','fl','south']).any()
    assert d.boundary.dtype==bool
    assert d[['flag','score','fit','loss_hold','n_obs','delay_2241','hz_2241','hz_2314','delay_0011','hz_0011','delay_0019']].notna().all().all()
    d['next']=0.
    for w,obs in [('from22',[('delay_2241',29.),('hz_2241',7.)]),('from23',[('hz_2314',7.)]),
                  ('d',[('delay_0011',29.),('hz_0011',7.)]),('last',[('delay_0019',62.)])]:
        z=d.hold==w
        d.loc[z,'next']=sum((d.loc[z,k]/v)**2 for k,v in obs)
        assert (d.loc[z,'next']<=d.loc[z,'loss_hold']+.0001).all()
    assert np.allclose(d[d.hold=='last']['next'],d[d.hold=='last'].loss_hold,atol=.0001)
    return d
def calc(d):
    out=[];detail=[]
    for word,g in d.groupby('hold'):
        h=g.sort_values(['score','case'])
        family=h.family.to_numpy()
        stamp=h.stamp.to_numpy();bound=h.boundary.to_numpy()
        for fam,clock,clean in product(FAMILY+['pool'],CLK+[0],[0,1]):
            ix=((family==fam) if fam!='pool' else np.ones(len(h),bool))
            if clock:ix&=stamp==clock
            if clean:ix&=~bound
            a=h.iloc[np.flatnonzero(ix)]
            y=a.south.to_numpy();score=a.score.to_numpy()
            loss=a.loss_hold.to_numpy();nxt=a['next'].to_numpy()
            ids=a.index.values
            for kind,lo,hi in cfg():
                flags=(y>=lo)&(y<=hi)
                keys=dict(group=fam,clock=clock,clean=clean,window=kind,lo=lo,hi=hi)
                idx=np.flatnonzero(flags)
                p=dict(**keys,hold=word,n=len(idx))
                out.append(p)
                if not len(idx):continue
                i=idx[0]
                p.update(id=ids[i],cost=score[i],loss=loss[i],sequential=nxt[i])
                for lim,suf in [(.5,'05'),(1.,'10')]:
                    sel=idx[score[idx]<=score[i]+lim+1.e-10]
                    p['k'+suf]=len(sel)
                    quant=np.quantile(np.array([loss[sel],nxt[sel]]),[.1,.5,.9],axis=1)
                    for j,tag in enumerate(['q10','q50','q90']):
                        p[tag+'b'+suf],p[tag+'s'+suf]=quant[j]
    a=pd.DataFrame(out)
    a['id']=a.id.astype('Int64')
    p=a.merge(d.drop(columns='hold'),how='left',left_on='id',right_index=True,validate='many_to_one')
    assert len(p)==len(a)==len(list(cfg()))*3*6*2*8
    return p
KEYS='group clock clean window lo hi'.split()
def summarize(p):
    ref=p[p.hold=='all'].set_index(KEYS)[['case','south','lon','mode','stamp','fl','score','phase','boundary','clip','k10']].copy()
    for metric,words,kind in [('blocked',BLOCK,'b'),('chain',CHAIN,'s')]:
        label='loss' if kind=='b' else 'sequential'
        t=p[p.hold.isin(words)]
        g=t.groupby(KEYS,sort=False)
        n=g[label].count()
        ref[metric+'_folds']=n
        ref[metric]=g[label].sum(min_count=4)
        ref[metric+'_bound']=g.boundary.sum(min_count=4)
        ref[metric+'_clip']=t.assign(extra=np.where(t['clip'].isna(),np.nan,t['clip']>1.e-6)).groupby(KEYS).extra.sum(min_count=4)
        ref[metric+'_best_s']=g.south.min()
        ref[metric+'_last_s']=g.south.max()
        for word in words:
            for j,var in [('loss',label),('stamp','stamp')]:
                ref[metric+'_'+word+'_'+j]=t[t.hold==word].set_index(KEYS)[var]
        for suf in ['05','10']:
            ref[metric+'_n'+suf]=g['k'+suf].sum(min_count=4)
            for tag in ['q10','q50','q90']:
                ref[metric+'_'+tag+'_'+suf]=g[tag+kind+suf].sum(min_count=4)
        if kind=='b':
            assert g.n_obs.sum(min_count=4)[n==4].eq(13.).all()
    return ref.reset_index()
def check(q):
    old=pd.read_csv(ROOT/'block_windows.csv')
    old=old[old.family.isin(FAMILY)].copy()
    z=q[(q.clean==0)&(q.clock==2110)&(q.window!='slide')&q.group.isin(FAMILY)].copy()
    z['band']=z.apply(lambda r:'all' if r.window=='all' else f'{r.lo:g}-{r.hi:g}',axis=1)
    t=z.merge(old,left_on=['group','band'],right_on=['family','band'])
    assert len(t)==14 and np.allclose(t.blocked,t.square,rtol=1.e-7,atol=1.e-6)
def run():
    d=read()
    p=calc(d);q=summarize(p);check(q)
    for name,t in [('selection',p.drop(columns='id')),('scores',q)]:
        t.to_csv(ROOT/f'rolling_{name}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    fixed=q[(q.window!='slide')&(q.group!='pool')]
    fixed.to_csv(ROOT/'rolling_bands.csv',index=False,float_format='%.6f')
    a=fixed.query('clean==0 and clock==0')
    print(a[['group','lo','hi','stamp','south','score','blocked','blocked_bound','chain','blocked_q50_10','chain_q50_10']].round(2).to_string(index=False))
    print(q.query('window=="slide"').groupby(['group','clean'])[['score','blocked','chain']].count().to_string())
    print('valid',len(d),len(p),len(q))
if __name__=='__main__':run()
