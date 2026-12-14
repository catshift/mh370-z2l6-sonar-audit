"""Propagate cruise controls through terminal observations to sea level.
A conditional sensitivity test. No information about map features in generating the end states.
"""
from bridge import *
from scipy.spatial import cKDTree
import itertools
def paths(idx,frame=None):
    a=pd.read_csv(HOME/'forward_fits.csv.gz') if frame is None else frame
    assert np.array_equal(a.trajectory,a.index)
    d=a.iloc[idx]
    controls=np.array(list(itertools.product(range(4),range(len(co.WARM)),range(len(co.ERROR)))),dtype=int)
    g,u,z=np.tile(controls,(len(d),1)).T
    m=d.iloc[np.repeat(np.arange(len(d)),len(controls))]
    k=m.km0019.to_numpy()
    height=np.array([3.048,6.096,9.144,-1.])[g]
    height[g==3]=k[g==3]
    ok=height<=k
    w,w2=np.asarray(co.WARM)[u].T;e,e2=np.asarray(co.ERROR)[z].T
    q=co.solution(m.lon.to_numpy(),m.south.to_numpy(),height,m.gs0019.to_numpy(),m.az0019.to_numpy(),w1=w,w2=w2,err1=e,err2=e2)
    co.check({k:v[::110] for k,v in q.items()})
    assert np.max(abs(q['bt1'][g==1]-18400.-m.delay_0019.to_numpy()[g==1]))<.00005
    score=maskcalc(None,q)
    v=q['rate2']*co.SCALE
    a=q['h2']*1000.
    assert a.min()>0 and v.min()>0
    p=np.flatnonzero(ok&(score<=2.))
    values=[]
    for sc,t in enumerate([a/v,co.secs(a,v,v+5.*q['mean_g']*co.G,5.),co.secs(a,v,.5*v,15.)]):
        x,y,_=G.fwd(q['x2'][p],-q['s2'][p],q['b'][p],t[p]*q['kt'][p]*co.KTS)
        values.append(pd.DataFrame(dict(tid=m.trajectory.to_numpy('i4')[p],level=g[p].astype('i1'),warm=u[p].astype('i1'),
            err=z[p].astype('i1'),rule=np.full(len(p),sc,'i1'),ratio=score[p],x=x,y=y)))
    return pd.concat(values,ignore_index=True),np.count_nonzero(ok)*3
def allpaths():
    st=time.monotonic()
    n=len(pd.read_csv(HOME/'forward_fits.csv.gz'))
    batches=[np.arange(i,min(i+600,n)) for i in range(0,n,600)]
    frames=[];total=0
    with cf.ThreadPoolExecutor(4) as pool:
        for i,(part,tested) in enumerate(pool.map(paths,batches)):
            frames.append(part);total+=tested
            if i%8==0:print('batch',i,len(part),round(time.monotonic()-st,1),flush=True)
    a=pd.concat(frames,ignore_index=True)
    print('passed',len(a),'of',total,round(time.monotonic()-st,1),flush=True)
    np.savez(WORK/'impacts.npz',**{c:a[c].values for c in a},tested=total)
def xyz(x,y):
    lon,lat=np.radians([x,y])
    return np.stack([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)],axis=1)
def controls():
    loc=[]
    for r in targets().itertuples():
        for km in ([0,5,10] if r.id in TEST else [0]):
            for direction in (range(0,360,45) if km else [0]):
                x,y,_=G.fwd(r.lon,-r.south,direction,km*1000.)
                loc.append(dict(id=r.id,lon=x,lat=y,km=km,dir=direction))
    return pd.DataFrame(loc)
def nearest(x,y,t):
    # Latitude and longitude mapped to unit sphere for first pass, refine on ellipsoid.
    # Ratio of largest to smallest scale of WGS84 meridional and parallel metric <1.011.
    xx,yy=t.lon.values,t.lat.values
    e=xyz(xx,yy)
    tree=cKDTree(xyz(x,y))
    d,j=tree.query(e)
    # Any true nearer neighbour must lie within this expanded chord radius.
    groups=tree.query_ball_point(e,d*1.02+1e-11)
    out=[];dist=[]
    for q,r,c in zip(xx,yy,groups):
        if len(c)==1:
            k=c[0];dis=G.inv(x[k],y[k],q,r)[2]
        else:
            zz=G.inv(x[c],y[c],np.full(len(c),q),np.full(len(c),r))[2]
            m=zz.argmin();k=c[m];dis=zz[m]
        out.append(k);dist.append(dis)
    return np.array(out),np.array(dist)*.001
def evaluate():
    st=time.monotonic();t=controls()
    g=pd.read_csv(HOME/'forward_fits.csv.gz')
    b=np.load(WORK/'impacts.npz')
    a=pd.DataFrame({c:b[c] for c in b if c!='tested'})
    tid=a.tid.to_numpy()
    print('loaded',len(a),int(b['tested']),flush=True)
    held=g.hold.eq('last').to_numpy()[tid];scores=g.score.to_numpy()[tid]
    fast=a.rule.to_numpy()!=2
    sets={'broad':np.ones(len(a),bool),'fast':fast,'six':fast&(a.level.to_numpy()==1),
        'coarse':g.offset.to_numpy()[tid]==0,'plain':fast&(a.err.to_numpy()==co.ERROR.index((0.,0.))),
        'common':fast&(a.level.to_numpy()==1)&(a.err.to_numpy()==co.ERROR.index((0.,0.)))&(a.warm.to_numpy()==co.WARM.index((0.,0.)))}
    rows=[];stats=[];i=0
    for hold,v in [('last',held),('all',~held)]:
        for maxscore,limit,(subset,sel) in itertools.product([6,10,20],[1,2],sets.items()):
            if (maxscore!=10 or limit!=1) and subset not in ['broad','fast']:continue
            ok=v&(scores<=maxscore)&sel&(a.ratio.to_numpy()<=limit)
            card=dict(hold=hold,cap=maxscore,end=limit,subset=subset)
            ids=np.flatnonzero(ok);sub=a.iloc[ids]
            stats.append(dict(**card,n=len(ids),fits=sub.tid.nunique(),tested=int(b['tested'])))
            if len(ids)==0:continue
            j,km=nearest(sub.x.to_numpy(),sub.y.to_numpy(),t)
            test=t.copy()
            for k,val in card.items():test[k]=val
            p=sub.iloc[j].reset_index(drop=True)
            test['dist']=km
            for c in p:test[c]=p[c]
            test['score']=g.score.to_numpy()[p.tid]
            rows.append(test)
            if i%4==0:print(i,card,len(ids),round(time.monotonic()-st,1),flush=True)
            i+=1
    d=pd.concat(rows,ignore_index=True)
    d.to_csv(HOME/'nearest.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    pd.DataFrame(stats).to_csv(HOME/'populations.csv',index=False,lineterminator='\n')
    test=d.query("km==0 and hold=='last' and cap==10 and end==1")
    print(test.pivot(index='id',columns='subset',values='dist').reindex(TEST).round(2).to_string())
    print('complete',round(time.monotonic()-st,1),flush=True)
if __name__=='__main__':
    if 'skip' not in sys.argv:allpaths()
    evaluate()
