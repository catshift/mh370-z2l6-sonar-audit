"""Swap the anchor using each short prediction separately. Credit: SOURCES.md."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase8'))
from low_check import *
import early as module
from dataclasses import replace
def anchors():
    q=pd.read_csv(HERE/'endpoint.csv')
    def fetch(name='corr',w=180,dr=0.,da=0.,method='ols',before=False,**extras):
        p=q[(q.name==name)&(q.w==w)&(q.dr==dr)&(q.da==da)&(q.method==method)&(q.ft.isna()|(q.ft==30000.))]
        assert len(p)==1
        r=p.iloc[0]
        kw=dict(speed=r.kt,bearing=r.b)
        if before:kw.update(time=80.73046875)
        return ((r.atX,r.atY) if before else (r.x,r.y)),dict(**kw,**extras)
    return dict(BW180=fetch(),BW90=fetch(w=90),BW30=fetch(before=True),published=fetch(name='csvC'),
        noCorrection=fetch(name='raw'),offset=fetch(dr=-.17,da=.2),weighted=fetch(method='time'),
        tight=fetch(pos=.5,ks=6.,bs=.6),wide=fetch(pos=3.,ks=18.,bs=2.),
        bend=fetch(shape='bend'))
def swap(h,tag,params):
    return replace(h,e=replace(h.e,start=tag,**params))
def runlinks(names):
    z=anchors()
    if not names:names=list(z)
    start=time.perf_counter()
    folder=HERE/'.cache'/'fit';folder.mkdir(exist_ok=True)
    src=''.join(hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ('south.py','cruise.py','low.py','north.py','early.py','cruise_grid.py','boeing.py','table4.csv'))+hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    out=[]
    for tag in names:
        xy,args=z[tag]
        module.EARLY[tag]=xy
        t=[]
        for j,key in enumerate(domain('none')):
            h=swap(make(*key),tag,args)
            digest=hashlib.sha256((src+str(h)+str(xy)).encode()).hexdigest()[:24]
            f=folder/(digest+'.csv')
            if not f.is_file():
                vals=fit(h,lat=S,iterations=23,seeds=3,jobs=6,profile=True)
                assert len(vals)==len(S)*5
                vals.to_csv(f.with_suffix('.tmp'),index=False)
                f.with_suffix('.tmp').replace(f)
            a=pd.read_csv(f)
            for k,v in zip(['fl','phase','family','slow','hold'],key):a[k]=v
            a['tag']=tag;t.append(a)
        g=pd.concat(t,ignore_index=True)
        print(tag,len(g),(g.flag!=0).sum(),round(time.perf_counter()-start,1),flush=True)
        out.append(g)
    if set(names)==set(z):aggregate(out)
def aggregate(out):
    base=pd.read_csv(ROOT/'low_none.csv.gz').assign(tag='previous')
    q=pd.concat([base,*out],ignore_index=True)
    q=q[q.flag==0].copy()
    q['band']=pd.cut(q.south,BINS,labels=NAMES,right=False).astype(str)
    keys=['tag','family']
    a=lowest(q,keys+['south'])
    a['relative']=a.score-a.groupby(keys).score.transform('min')
    a.to_csv(HERE/'link_profiles.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    b=lowest(q,keys+['band'])
    c=lowest(q,keys);c['band']='all'
    b=pd.concat([b,c],ignore_index=True)
    b.to_csv(HERE/'link_best.csv',index=False,float_format='%.8f')
    print(c.pivot(index='tag',columns='family',values='south'))
    print(c.pivot(index='tag',columns='family',values='score').round(3))
if __name__=='__main__':runlinks(sys.argv[1:])
