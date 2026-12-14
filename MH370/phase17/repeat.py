"""Replay the untrained terminal extension using refined cruise parameters.
Extra 22.5-degree control spokes are displaced from earlier 45-degree bearings."""
from impacts import *
flights=sys.modules.pop('scenarios',None)
import cross as c
import boundary as y
r=c.r
NAMES='B0006 B0007 B0010 B0011 B0014 B0025 B0070 B0086 B0106 B0001 slope34 slashA10 slashB10 weekB'.split()
S=['broad','fast','six','common']
def frame():
    centers=targets().set_index('id').loc[NAMES].reset_index()
    extra=[]
    for p in centers.itertuples():
        for km in [0,5,10]:
            for az in (np.arange(22.5,360,45) if km else [0]):
                x,lat,_=G.fwd(p.lon,-p.south,az,km*1000.)
                extra.append(dict(id=p.id,km=km,dir=az,lon=x,lat=lat))
    return pd.DataFrame(extra)
def projection(f):
    index=np.flatnonzero((f.hold=='last')&(f.score<=10.))
    jobs=[index[i:i+500] for i in range(0,len(index),500)]
    with cf.ThreadPoolExecutor(4) as pool:trials=list(pool.map(lambda z:paths(z,f),jobs))
    samples=pd.concat([x for x,_ in trials],ignore_index=True)
    return samples[samples.ratio<=1.].reset_index(drop=True)
def tests(f,version,buf):
    t=frame();a=projection(f)
    x=a.x.values;w=a.y.values
    empty,grid=c.pixels(y.m,x,w)
    old=r.sh.contains_xy(y.old,*r.base.xy(x,w))
    residual=empty&~old
    stable=y.buffered(np.flatnonzero(residual),a)
    scores=pd.DataFrame([dict(version=version,passed=len(a),fits=a.tid.nunique(),grid=grid.sum(),empty=empty.sum(),residual=residual.sum(),stable=stable.sum())])
    z=a[stable].copy()
    z['version']=version
    u=z.merge(f,left_on='tid',right_on='trajectory')
    print(scores.to_dict('records'),u.groupby(['rule','level','fl','err','warm']).size().to_dict(),flush=True)
    results=[]
    mask=(a.rule<2)
    for k,subset in zip(S,[a.rule>=0,mask,mask&(a.level==1),mask&(a.level==1)&(a.err==0)&(a.warm==0)]):
        p=a[subset]
        j,d=nearest(p.x.to_numpy(),p.y.to_numpy(),t)
        d1=t.assign(version=version,subset=k,km_to_end=d)
        for name in ['x','y','tid','rule','warm','err','level']:d1[name]=p[name].to_numpy()[j]
        results.append(d1)
    full=pd.concat(results,ignore_index=True)
    if version=='main':
        ref=buf.query("hold=='last' and cap==10 and end==1 and km==0 and id in @NAMES and subset in @S")
        test=full[full.km==0].merge(ref[['id','subset','dist']],on=['id','subset'],validate='one_to_one')
        assert len(test)==56 and abs(test.km_to_end-test.dist).max()<1.e-6
        assert stable.sum()==1185 and len(a)==822300
    return full,scores,z
def run():
    a=pd.read_csv(HOME/'forward_fits.csv.gz')
    b=pd.read_csv(HOME/'refit.csv.gz').set_index('trajectory')
    buf=pd.read_csv(HOME/'nearest.csv.gz')
    y.m=c.st.Measure(0)
    y.old=r.combo().buffer(2.)
    r.sh.prepare(y.old)
    parts=[]
    for version,prefix in [('main',None),('fixed','fix_'),('updated','')]:
        f=a.copy()
        if prefix is not None:
            for k in 'lon score delay_0011 hz_0011 delay_0019 gs0019 az0019 km0019 slack'.split():
                f.loc[b.index,k]=b[prefix+k].values
        parts.append(tests(f,version,buf))
    d=pd.concat([t[0] for t in parts],ignore_index=True)
    summary=pd.concat([t[1] for t in parts],ignore_index=True)
    q=pd.concat([t[2] for t in parts],ignore_index=True)
    ids=['tid','level','warm','err','rule']
    for version in ['main','fixed','updated']:
        h=q[q.version=='main'].merge(q[q.version==version],on=ids,validate='one_to_one')
        delta=G.inv(h.x_x,h.y_x,h.x_y,h.y_y)[2]
        summary.loc[summary.version==version,['same','move50m','move_max_m']]=[len(h),np.median(delta),delta.max()]
    print(summary.to_string(index=False))
    v=d[d.km==0].pivot(index=['id','subset'],columns='version',values='km_to_end')
    print((v.updated-v.main).abs().describe())
    summary.to_csv(HOME/'repeat_counts.csv',index=False,float_format='%.5f',lineterminator='\n')
    d.to_csv(HOME/'repeat_near.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    q.to_csv(HOME/'repeat_points.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':run()
