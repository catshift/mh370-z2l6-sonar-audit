"""Verify training-based filtering and join compact output. No native dependencies."""
from rolling_check import ROOT,WORDS,CHAIN,BLOCK,CLK,FAMILY
import numpy as np,pandas as pd
ADDED=[2000,2020,2050,2100,2105,2115,2120,2130]
ALL=sorted(CLK+ADDED)
K=['stamp','family','hold']
def test():
    original=[];fine=[]
    for w in WORDS:
        a=pd.read_csv(ROOT/f'roll_{w}.csv.gz')
        b=pd.read_csv(ROOT/f'times_{w}.csv.gz')
        f=pd.read_csv(ROOT/f'fine_{w}.csv.gz')
        q=pd.concat([a[a.south.between(34.,36.5)],b],ignore_index=True)
        assert q.hold.eq(w).all() and set(q.stamp)==set(ALL) and q.case.is_unique
        assert q.groupby(K).size().eq(720).all() and len(q)==18720
        assert not q.duplicated(K+['slow','phase','mode','fl','south']).any()
        select=q.score<=q.groupby(K).score.transform('min')+1.
        chosen=q[select].set_index('case').loc[f.case]
        assert f.case.is_unique and len(f)==sum(select)
        for col in K+['slow','phase','mode','fl','south']:
            assert (chosen[col].to_numpy()==f[col].to_numpy()).all()
        for col in ['score','delay_0019','loss_hold']:
            assert np.allclose(chosen[col],f['prev_'+col],atol=1.e-7,rtol=0.)
        original.append(q)
        fine.append(f[q.columns])
    for z,name in [(original,'initial'),(fine,'fine')]:
        d=pd.concat(z,ignore_index=True)
        assert d.flag.eq(0).all() and d.case.is_unique
        d['chain']=0.
        for word,obs in [('from22',[('delay_2241',29.),('hz_2241',7.)]),('from23',[('hz_2314',7.)]),
                         ('d',[('delay_0011',29.),('hz_0011',7.)]),('last',[('delay_0019',62.)])]:
            flag=d.hold.eq(word)
            d.loc[flag,'chain']=sum((d.loc[flag,col]/scale)**2 for col,scale in obs)
        yield name,d
def run():
    scores=[];selection=[]
    methods={'any5':CLK,'any13':ALL,'without2110':[t for t in ALL if t!=2110],**{str(c):[c] for c in ALL}}
    old=pd.read_csv(ROOT/'rolling_bands.csv').query('lo==34 and hi==36.5 and clean==0 and clock==0').set_index('group')
    for step,d in test():
        print(step,len(d))
        for family in FAMILY:
            g=d[d.family==family].sort_values(['score','case'])
            for kind,choices in methods.items():
                t=g[g.stamp.isin(choices)]
                keys={'method':step,'family':family,'choice':kind}
                best=t.drop_duplicates('hold').set_index('hold')
                assert set(best.index)==set(WORDS)
                for w,v in best.iterrows():
                    selection.append(dict(v.to_dict(),hold=w,method=step,choice=kind,n=(t.hold==w).sum()))
                h=best.loc['all']
                a=dict(**keys,case=h.case,stamp=h.stamp,south=h.south,train=h.score,mode=h['mode'],fl=h.fl,
                    blocked=best.loc[BLOCK].loss_hold.sum(),chain=best.loc[CHAIN].chain.sum(),
                    blocked_touch=best.loc[BLOCK].boundary.sum(),chain_touch=best.loc[CHAIN].boundary.sum(),
                    d_stamp=best.loc['d','stamp'],d_train=best.loc['d','score'],d_delay=best.loc['d','delay_0019'],d_loss=best.loc['d','loss_hold'])
                scores.append(a)
                if step=='initial' and kind=='any5':
                    for var in ['train','blocked','chain']:
                        assert np.isclose(old.loc[family,'score' if var=='train' else var],a[var],atol=1.e-5)
    out=pd.DataFrame(scores);sel=pd.DataFrame(selection)
    assert len(out)==64 and len(sel)==512
    out.to_csv(ROOT/'local_metrics.csv',index=False,float_format='%.8f',lineterminator='\n')
    sel.to_csv(ROOT/'local_selection.csv',index=False,float_format='%.8f',lineterminator='\n')
    print(out[out.choice.isin(['any5','any13','without2110','2110'])][['method','family','choice','stamp','south','train','blocked','chain','d_stamp','d_delay']].round(3).to_string(index=False))
    p=sel[sel.choice.str.fullmatch(r'[0-9]{4}')].pivot(index=['hold','family','choice'],columns='method',values=['case','score','delay_0019'])
    print('changed',sum(p['case']['initial']!=p['case']['fine']),len(p))
    pred=pd.read_csv(ROOT/'paired_forward.csv')
    assert (pred[pred.trial==pred.anchor].shift_km.max()<.002)
    for k,g in pred.groupby('anchor'):
        u=g.pivot(index='trial',columns='step',values='delay_0019')
        assert (u[10.]-u[40.]).abs().max()<.011
    if (ROOT/'fixed_steps.csv.gz').exists():
        f=pd.read_csv(ROOT/'fixed_steps.csv.gz')
        assert len(f)==12072 and f.case.is_unique
        print('numerical',np.max(abs(f.delay_0019_80-f.delay_0019_10)))
if __name__=='__main__':run()
