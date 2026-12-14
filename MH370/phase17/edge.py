"""A local sensitivity test around the corner identified by cross.py.
Starts with a flight level, but the vertical offsets are in geometric km.
"""
from bridge import *
# The earlier flight fitting and diagram scripts both use a local scenarios.py.
flight_scenarios=sys.modules.pop('scenarios',None)
import cross as c
r=c.r
def stable(x,y):
    blank,inside=c.pixels(m,x,y)
    u,v=r.base.xy(x,y)
    return blank&~r.sh.contains_xy(archive,u,v),~inside&~r.sh.contains_xy(archive,u,v)
def totals(z,idx,k):
    # Ignore outside the mosaic grid when testing stability.
    a=z['alt'];t=z['time'];horizontal=z['ground'];v=z['sink']
    x,y,_=G.fwd(z['x2'],-z['s2'],z['b'],horizontal)
    eligible,out=stable(x,y)
    ids=np.flatnonzero(eligible)
    for deg in [0,90,180,270]:
        if not len(ids):break
        u,w,_=G.fwd(x[ids],y[ids],np.full(len(ids),deg,dtype=float),np.full(len(ids),1000.))
        yes,_=stable(u,w)
        ids=ids[yes]
    keep=np.zeros(len(x),bool);keep[ids]=True
    # There are two groups for residual error=0 (identical, labelled separately).
    labels=idx
    nmod=6*2*7
    counts=[np.bincount(labels[b],minlength=nmod) for b in (np.ones(len(x),bool),eligible,out,keep)]
    q=pd.DataFrame(dict(code=np.arange(nmod),passed=counts[0],empty=counts[1],outside=counts[2],stable=counts[3]))
    for name,val in k.items():q[name]=val
    if not len(ids):return q,None
    h=pd.DataFrame(dict(tid=z['tid'][ids],lon=x[ids],lat=y[ids],code=labels[ids],time=t[ids],h=a[ids],speed=v[ids],**k))
    return q,h
def run():
    global m,archive
    s=time.monotonic()
    m=c.st.Measure(0)
    archive=r.combo().buffer(2.)
    r.sh.prepare(archive)
    a=pd.read_csv(HOME/'forward_fits.csv.gz')
    a=a[(a.hold=='last')&(a.score<=10.)&(a.fl==390.)]
    import itertools
    p=pd.DataFrame(list(itertools.product([0.,.25,.50,1.,2.,4.],['equal','first0'],np.arange(-28.,15.,7.))),columns=['down','err','e2'])
    p['e1']=np.where(p.err=='first0',0.,p.e2)
    p['code']=np.arange(len(p))
    d=a.merge(p,how='cross')
    alt=(d.km0019-d.down).to_numpy()
    q=co.solution(d.lon.to_numpy(),d.south.to_numpy(),alt,d.gs0019.to_numpy(),d.az0019.to_numpy(),
                   err1=d.e1.to_numpy(),err2=d.e2.to_numpy())
    co.check(q)
    keep=maskcalc(None,q)<=1.
    print('tracks',len(a),'start',len(d),'end',keep.sum(),flush=True)
    z={k:q[k][keep] for k in ['x2','s2','kt','b','rate2','h2']}
    z.update(alt=alt[keep],tid=d.trajectory.to_numpy()[keep])
    v=z['rate2']*co.SCALE
    arr=[];examples=[]
    for sink in [1.,.90,.80,.70,.65,.60,.55,.50,.40]:
        t=co.secs(z['h2']*1000.,v,v*sink,15.)
        assert t.min()>=15.
        z.update(time=t,sink=v)
        for gs in [1.,.9,.8]:
            z['ground']=z['kt']*co.KTS*(15.*.5*(1+gs)+(t-15.)*gs)
            h,tbl=totals(z,d.code.to_numpy()[keep],dict(vend=sink,gend=gs))
            arr.append(h)
            if tbl is not None:examples.append(tbl)
        print(sink,[b.stable.sum() for b in arr[-3:]],round(time.monotonic()-s,1),flush=True)
    z=pd.concat(arr).merge(p,on='code')
    w=pd.concat(examples).merge(p,on='code')
    assert len(w)==z.stable.sum()
    base=w.query("err=='equal' and e2==-28 and down==0 and vend==.5 and gend==1").sort_values('tid')
    comp=pd.read_csv(HOME/'cross_tail.csv.gz').query("stable and err==1 and warm==0").sort_values('tid')
    assert np.array_equal(base.tid.values,comp.tid.values)
    assert G.inv(base.lon,base.lat,comp.x,comp.y)[2].max()<.01
    z.to_csv(HOME/'edge_counts.csv',index=False,lineterminator='\n')
    w.to_csv(HOME/'edge_stable.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    print(len(w),'stable',len(base),'matched')
if __name__=='__main__':run()
