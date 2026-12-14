"""Use locked pre-discovery forecasts; translate each true polygon along the same arc spline."""
from pathlib import Path
import sys,json
import pandas as pd,numpy as np
import shapely as sh
from shapely.geometry import shape
from scipy.spatial import cKDTree
P=Path(__file__).resolve().parent
R=P.parent
sys.path[:0]=[str(R/'phase17'),str(R/'phase79')]
import impacts as im
import strip79 as strip
def shapes():
    out=[]
    for f in json.loads((R/'phase82'/'panels.geojson').read_text(encoding='utf8'))['features']:
        g=shape(f['geometry'])
        q=sh.transform(g,lambda a:np.column_stack(strip.sc(*a.T)))
        assert q.is_valid
        k=f['properties']
        assert abs(q.area/k['km2']-1)<.015
        out.append((k['id'],k['block'],q,g))
    return out
def data():
    a=pd.read_csv(R/'phase17'/'forward_fits.csv.gz')
    a=a.rename(columns={'trajectory':'tid','lon':'lon1'})
    with np.load(R/'phase17'/'.cache'/'impacts.npz') as b:
        v=pd.DataFrame({k:b[k] for k in b if k!='tested'})
    a=a[a.hold.eq('last')&(a.score<=10)]
    v=v[v.ratio<=1].merge(a,on='tid')
    assert len(v)==822300
    p=v[v.y.between(-35.4,-32.2)&v.x.between(92,97)].copy()
    s,c=strip.sc(p.x.values,p.y.values)
    p['s']=s;p['c']=c
    print(len(v),len(p),flush=True)
    return p.reset_index(drop=True)
def run():
    a=data()
    tree=cKDTree(a[['s','c']])
    z=shapes()
    hits=[]
    for name,block,q,g in z:
        x,y,X,Y=q.bounds
        m=np.array([x+X,y+Y])*.5
        radius=.5*np.hypot(X-x,Y-y)
        sh.prepare(q)
        for shift in range(-60,61):
            j=tree.query_ball_point(m+[shift,0],radius+1e-5)
            if not len(j):continue
            j=np.array(j)
            ok=sh.contains_xy(q,a.s.values[j]-shift,a.c.values[j])
            if shift==0:
                direct=sh.contains_xy(g,a.x.values,a.y.values)
                assert set(np.flatnonzero(direct))==set(j[ok])
            if not ok.any():continue
            hits.append(a.iloc[j[ok]].assign(move=shift,id=name,block=block))
    d=pd.concat(hits,ignore_index=True)
    assert not d.duplicated(['move','tid','warm','rule','level','err']).any()
    out=d[d.move==0].sort_values(['id','score','tid','rule','level','warm','err'])
    out.to_csv(P/'overlap.csv.gz',index=False,float_format='%.10g',compression={'method':'gzip','mtime':0})
    fast=d.rule.ne(2);fuel=d.slack.abs()<=2
    common=(d.warm==im.co.WARM.index((0.,0.)))&(d.err==im.co.ERROR.index((0.,0.)))
    tests=dict(all=d.tid>=0,fast=fast,better=d.score<=6,fuel=fuel,lower=d.level!=3,plain=common,
               combined=fuel&fast&(d.level!=3)&(d.score<=6),neutral=common&fuel&fast&(d.level!=3)&(d.score<=6),
               interior=~d.boundary)
    rows=[]
    for key,sel in tests.items():
        for loc,test in [('all',d.tid>=0),('G04',d.block.eq(4)),('largest',d.id.eq('Go-0005'))]:
            f=d[sel&test].groupby('move').agg(cases=('tid','size'),parents=('case','nunique'),tracks=('tid','nunique'),
                panels=('id','nunique'),blocks=('block','nunique'),best=('score','min')).reindex(range(-60,61))
            f['condition']=key;f['site']=loc
            for k in ['cases','parents','tracks','panels','blocks']:f[k]=f[k].fillna(0).astype(int)
            rows.append(f.reset_index())
    q=pd.concat(rows)
    q.to_csv(P/'translations.csv',index=False,float_format='%.9f')
    rows=[]
    for (condition,site),u in q.groupby(['condition','site'],sort=False):
        b=u[u.move==0].iloc[0];ctl=u[u.move!=0]
        r=dict(condition=condition,site=site)
        for k in ['cases','parents','tracks','panels','blocks','best']:
            r[k]=b[k]
            r[k+'_matched']=int((ctl[k]>=b[k]).sum()) if k!='best' else int((ctl.best<=b.best).sum()) if np.isfinite(b.best) else np.nan
        r['any_controls']=(ctl.cases>0).sum()
        rows.append(r)
    p=pd.DataFrame(rows)
    p.to_csv(P/'tests.csv',index=False,float_format='%.9f')
    print(p[['condition','site','cases','parents','panels','panels_matched','blocks','best','best_matched','any_controls']].round(3).to_string(index=False))
    print(out.groupby('block').agg({'score':'min','id':'nunique','case':'nunique','tid':'nunique'}))
if __name__=='__main__':run()
