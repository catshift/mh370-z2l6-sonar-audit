"""Use the same linking rule at 8 bearing offsets, in km, versus the centre.
No re-interpretation of an offset as containing the original feature.
"""
from bridge import *
from collections import namedtuple
Site=namedtuple("Site","id lon south")
NAMES='weekB slashB10 slashA10 B0001 B0006 B0007 B0011 B0014 B0025 B0070 slope34'.split()
def task(t):
    r,km,a=t
    x,y,_=G.fwd(r.lon,-r.south,a,1000.*km)
    v=Site(r.id,x,-y)
    out=testsite(v,10)
    return [dict(**q,km=km,radial=a,lon=x,south=-y) for q in out]
if __name__=='__main__':
    s=time.monotonic()
    pts=targets()
    jobs=[(r,k,a) for r in pts[pts.id.isin(NAMES)].itertuples(index=False) for k in [0.,2.,5.,10.] for a in (range(0,360,45) if k else [0])]
    data=[]
    with cf.ThreadPoolExecutor(6) as pool:
        for i,vals in enumerate(pool.map(task,jobs),1):
            data.extend(vals)
            if i%25==0:print(i,round(time.monotonic()-s,1),flush=True)
    a=pd.DataFrame(data)
    a.to_csv(HOME/'shift.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    z=a.assign(ok1=a.passed1.gt(0),ok2=a.passed2.gt(0)).groupby(['id','km','group']).agg(n=('group','size'),one=('ok1','sum'),two=('ok2','sum')).reset_index()
    z.to_csv(HOME/'shift_summary.csv',index=False,lineterminator='\n')
    print(z[z.group=='any'].pivot(index='id',columns='km',values='one'))
