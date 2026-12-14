"""Expand the held-out test across the latitude range and the coarse pilot fits."""
import forward as f
from forward import *
from impacts import paths,cf
E=HOME/'extended'
def wide():
    E.mkdir(exist_ok=True)
    d=pd.read_csv(r.FOLDER/'raw_last.csv.gz',low_memory=False)
    assert len(d)==46800 and (d.flag==0).all()
    src=pd.read_csv(SOURCE/'roll_last.csv.gz')
    assert list(src.case)==list(d.case) and np.allclose(src.score,d.score,atol=1.e-6)
    fields='case south lon score delay_0019 gs0019 az0019 km0019 stamp family fl phase slow'.split()
    d[fields].to_csv(E/'coarse.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    q=d[d.south.between(24.5,40.)&~d.south.between(32.,38.5)].sort_values(['score','case'])
    q=q.groupby(['stamp','family','south']).head(2).copy()
    q['rank']=q.groupby(['stamp','family','south']).cumcount()+1
    assert len(q)==360 and q.case.is_unique
    q.to_csv(E/'forward_seeds.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    f.refine(E)
def items(source):
    if source=='full':
        a=pd.concat([pd.read_csv(k/'forward_fits.csv.gz').query("hold=='last'") for k in [HOME,E]],ignore_index=True)
        assert len(a)==32640 and a.south.min()==24.25 and a.south.max()==40.25
    else:a=pd.read_csv(E/'coarse.csv.gz')
    a['trajectory']=np.arange(len(a))
    return a
def create(source):
    a=items(source)
    s=np.flatnonzero(a.score.values<=20.)
    chunks=[s[i:i+480] for i in range(0,len(s),480)]
    with cf.ThreadPoolExecutor(4) as pool:ans=list(pool.map(lambda k:paths(k,a),chunks))
    points=pd.concat([x for x,_ in ans],ignore_index=True)
    g=a.iloc[points.tid]
    G=f.r.GEOD
    v=g.gs0019.values*(1852./3600.)
    x,y,_=G.fwd(g.lon.values,-g.south.values,g.az0019.values,v*8.027)
    b,_,d=G.inv(x,y,points.x.values,points.y.values)
    assert abs((b-g.az0019.values+180.)%360.-180.).max()<1.e-5
    points['emit']=1177.443+d/v
    points['score']=g.score.values
    print(source,len(s),sum(v for _,v in ans),len(points),flush=True)
    np.savez(WORK/('bigger_'+source+'.npz'),**{c:points[c].to_numpy() for c in points})
if __name__=='__main__':
    if 'skip' not in sys.argv:wide()
    for name in ['coarse','full']:create(name)
