"""Halve integration increments, continuing the optimization from the original solutions.
Only compare training scores within (hold, stamp, family). Never change a held-out case's mask.
"""
from local_time import *
import argparse
ORDER=['d','a','all','from22','from23','last','b','c']
KEY=['fl','phase','family','slow','hold','stamp']
def loadgroup(w,k):
    src=(FOLDER/f'raw_{w}.csv.gz') if k=='original' else (LOCAL/f'add_{w}.csv.gz')
    q=pd.read_csv(src,low_memory=False)
    q=q[q.south.between(34.,36.5)].copy()
    times=list(TIMES) if k=='original' else EXTRA
    assert set(q.stamp)==set(times) and len(q)==1440*len(times) and q.hold.eq(w).all()
    assert q.case.is_unique and q.flag.eq(0).all()
    keep=q.score<=q.groupby(['stamp','family']).score.transform('min')+1.
    return q.loc[keep].reset_index(drop=True)
def refine(w,k):
    q=loadgroup(w,k)
    result=[]
    for key,g in q.groupby(KEY,sort=False):
        h=timecase(*key)
        assert tuple(h.e.n.c.hold)==HOLDS2[w] and h.e.n.c.pivot==((key[-1]//100-18)*60+key[-1]%100)*60
        assert not g.duplicated(['south','mode']).any()
        a=fit(h,iterations=30,profile=True,start=g,step=40.,turnstep=4.5,jobs=5)
        assert len(a)==len(g) and a.flag.eq(0).all()
        b=g.iloc[a.seed.to_numpy()].reset_index(drop=True)
        assert (a['mode']==b['mode']).all() and (a.south==b.south).all()
        a['case']=b.case
        for name,val in zip(KEY,key):a[name]=val
        for name in ['score','loss_hold','delay_0019','boundary','seed']:a['prev_'+name]=b[name]
        result.append(losses(a,HOLDS2[w]))
    p=pd.concat(result,ignore_index=True)
    assert p.case.is_unique and set(p.case)==set(q.case)
    path=LOCAL/f'refine_{w}_{k}.csv.gz'
    p.to_csv(path.with_suffix('.tmp'),index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    path.with_suffix('.tmp').replace(path)
    return len(p)
def combine(w):
    a=pd.concat([pd.read_csv(LOCAL/f'refine_{w}_{k}.csv.gz') for k in ('original','extra')],ignore_index=True)
    assert a.case.is_unique and set(a.stamp)==set(ALLT)
    a=a.sort_values('case')
    a.to_csv(ROOT/f'fine_{w}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
def batch(words,mode):
    t0=time.perf_counter()
    for w in words:
        for k in ['original','extra']:
            if mode in ['run',k]:
                n=refine(w,k)
                print(w,k,n,round(time.perf_counter()-t0,2),flush=True)
        if mode in ['run','combine']:combine(w)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--mode',choices=['original','extra','run','combine'],default='run')
    p.add_argument('words',nargs='*')
    args=p.parse_args()
    batch(args.words or ORDER,args.mode)
