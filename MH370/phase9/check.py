"""Lightweight regression checks based on the saved summaries. No ocean downloads."""
from pathlib import Path
import pandas as pd, numpy as np
ROOT=Path(__file__).resolve().parent
def read(stem):
    f=ROOT/(stem+'.csv')
    return pd.read_csv(f if f.exists() else f.with_suffix('.csv.gz'))
def check():
    d=read('daily')
    assert d.n.sum()==387 and d.area.sum()==4274982 and len(d)==42
    assert np.isclose(d.union.sum(),3655680,atol=1)
    assert len(read('duplicates'))==18 and read('alignment').sort_values('correlation').iloc[-1].map_offset==0
    p=read('published')
    assert len(p)==323 and p.cell.is_unique and p.clean.min()>=13
    r=read('runs')
    assert r.n.sum()==11793600 and not r.exits.any() and len(r)==182
    a=read('profiles').query("seed==90370 and h==.25 and K==0 and 35.25<=south<37")
    assert len(a)==7*10*7 and a.one.max()==0
    z=read('correction_check')
    assert z.null.max()<1.e-8 and z.self_metre.max()<.02
    sc=read('block_summary').query('days>=14').groupby('length').mean(numeric_only=True)
    assert sc.energy.idxmin()==28 and .90<sc.loc[28,'cover90']<.915
    b=read('block_profiles').query("zone=='centre' and length==28")
    focus=b.query('35.25<=south<37')
    t=focus.groupby('field').hit.mean()
    assert len(t)==7 and .009<t.min()<.010 and .031<t.max()<.032
    assert (b.smaller<=b.hit).all() and (b.bigger>=b.hit).all() and not focus.stops.any()
    assert (focus.groupby(['field','seed']).hit.mean().unstack().diff(axis=1).abs().max().max()<.0013)
    eq=read('block_bands').query("zone=='within45' and length==28 and band=='34_38'").groupby(['field','seed']).hit.mean()
    f=b.query("34<=south<38").groupby(['field','seed']).hit.mean()
    assert np.allclose(eq,f,atol=1.e-6)
    w=read('photo_visits')
    assert len(w)==4900 and not w.filter(regex='_(before|after|on)$').to_numpy().any()
    h=read('photo_hits')
    assert (h.n==2048).all() and h.ever.sum()==1848 and h.march27.sum()==0
    s=read('site_hits')
    assert len(s)==86*7 and (s.n==16384).all()
    for q in (s,h):
        assert (q[[f'd{d}' for d in range(11,53)]].sum(axis=1)>=q.ever+q.multiple).all()
    print('OK. Daily geometry, figures, grouped predictions, resampling, site and image cross-checks.')
if __name__=='__main__':check()
