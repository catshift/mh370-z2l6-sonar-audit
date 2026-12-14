"""Invert the same local 8.027 s + three continuation rules as phase8.
The estimated impact is taken as a point, not an estimate of descent underwater.
"""
from pathlib import Path
import sys,os,hashlib,concurrent.futures as cf,time,json,functools
import numpy as np,pandas as pd
HOME=Path(__file__).resolve().parent
SOURCE=HOME.parent/'phase8'
sys.path.insert(0,str(SOURCE))
import continuation as co
G=co.GEOD
WORK=HOME/'.cache';WORK.mkdir(exist_ok=True)
EXAMPLES=['hold','faster5','halve15']
KEYS=['alt','kt','b','w1','w2','e1','e2','scenario']
def targets():
    out=[]
    def put(name,lon,lat,origin):
        out.append(dict(id=name,lon=float(lon),south=-float(lat),origin=origin))
    for k,fn in [('full','phase6/void_audit.csv'),('belt','phase10/gaps_audit.csv'),('union','phase10/verified25.csv')]:
        for row in pd.read_csv(HOME.parent/fn).itertuples():
            code=row.full_id if k=='union' else row.id
            if pd.isna(code):code='K'+str(row.k)
            put(code,row.x,row.y,k)
    for row in pd.read_csv(HOME.parent/'phase10/discs.csv').drop_duplicates('site').itertuples():
        put(row.site,row.lon,row.lat,'reference')
    lines=json.loads((HOME.parent/'phase12/diagram.geojson').read_text(encoding='utf-8'))['features']
    for line in lines:
        name=line['properties']['name']
        if not name.startswith('slash'):continue
        a,b=line['geometry']['coordinates']
        for i,(x,y) in enumerate([a]+G.npts(*a,*b,19)+[b]):put(name+str(i).zfill(2),x,y,'symbol')
    put('weekB',93.04,-34.56,'aligned')
    a=pd.DataFrame(out);a['id']=a.id.astype(str)
    dup=a.groupby('id')[['lon','south']].agg(lambda v:v.max()-v.min())
    if (dup>.001).any().any():print(dup[(dup>.001).any(axis=1)].to_string())
    b=a.drop_duplicates('id').copy()
    b['group']=a.groupby('id').origin.agg('+'.join).loc[b.id].to_numpy()
    return b.reset_index(drop=True)
@functools.lru_cache(None)
def grid(step=10):
    w=np.array(list(co.product([1.5,3.048,6.096,9.144,12.192],[250.,350.,430.,500.],
       np.arange(0.,360.,step),co.WARM,co.ERROR,range(3))),dtype=object)
    return np.column_stack([w[:,0],w[:,1],w[:,2],np.stack(w[:,3]),np.stack(w[:,4]),w[:,5]]).astype(float)
def prop(x,s,params):
    h,k,b,w,z,i,j,sc=params.T
    q=co.solution(x,s,h,k,b,w1=w,w2=z,err1=i,err2=j)
    v=q['rate2']*co.SCALE
    assert min(q['h2'])>0. and min(v)>0.
    t2=q['h2']*1000.
    t=np.where(sc==0,t2/v,np.where(sc==1,co.secs(t2,v,v+q['mean_g']*co.G*5.,5.),co.secs(t2,v,.5*v,15.)))
    u,y,_=G.fwd(q['x2'],-q['s2'],b,t*k*co.KTS)
    return q,t,u,-y
def solve(x,s,params):
    u,v=np.broadcast_arrays(np.asarray(x,float),np.asarray(s,float),params[:,0])[:2]
    a,c=u.copy(),v.copy()
    for z in range(12):
        q,t,p,h=prop(a,c,params)
        dx=u-p;dy=v-h
        if max(np.max(abs(dx)),np.max(abs(dy)))<1.e-7:break
        a+=dx;c+=dy
    else:raise ArithmeticError((x,s,np.max(abs(dx)),np.max(abs(dy))))
    check=G.inv(p,-h,u,-v)[2]
    assert np.max(check)<.02
    return q,t,check,z+1
def validate():
    d=pd.read_csv(SOURCE/'continuations.csv.gz')
    p=d[KEYS[:-1]].copy();p['scenario']=d['case'].map(EXAMPLES.index)
    q,t,c,it=solve(d.lon.to_numpy(),d.south.to_numpy(),p.to_numpy(float))
    co.check(q)
    dist=G.inv(q['x'],-q['s'],d.lon1,-d.source_s)[2]
    report=dict(n=len(d),max_iterations=it,impact_m=c.max(),origin_m=dist.max(),duration_s=abs(t-d.seconds2).max(),
                delay_us=abs(q['bt1']-18400.-d.delay).max())
    assert report['origin_m']<.03 and report['duration_s']<1.e-4 and report['delay_us']<.0002
    print(report,flush=True)
    pd.DataFrame([report]).to_csv(HOME/'closure.csv',index=False,lineterminator='\n')
def groups(params):
    h,k,b,w,z,i,j,sc=params.T
    south=(b>=150)&(b<=210);mid=h==6.096
    base=sc!=2
    return dict(mid7=south&mid&base,mid35=south&mid&base&(b%30==0),midFree=south&mid,
        southFast=south&base,south=south,allFast=base,all=np.ones(len(b),bool),
        midNom=south&mid&base&(i==0)&(j==0)&(w==0),midNoErr=south&mid&base&(i==0)&(j==0),
        highFast=south&(h==12.192)&base,lowFast=south&(h<=3.048)&base)
def measure(row,p):
    q,t,d,it=solve(row.lon,row.south,p)
    co.check({k:v[::1009] for k,v in q.items()})
    r1=q['bt1']-18400.
    r2=q['bt2']-18380.
    z1=abs(r1)/62.
    # Common solution satisfying both alternative interpretations as well.
    metrics={'one':z1,'a':np.maximum(z1,abs(r2)/43.),'b':np.maximum(z1,abs(r2-30.)/43.),
        'both':np.maximum(z1,(abs(r2-15.)+15.)/43.)}
    out=[];fine=[]
    for group,mask in groups(p).items():
        sel=np.flatnonzero(mask)
        v=dict(id=row.id,grp=group,n=len(sel),it=it,max_err_m=d.max(),
            delay_min=r1[sel].min(),delay_max=r1[sel].max(),step_min=r2[sel].min(),step_max=r2[sel].max())
        for key,metric in metrics.items():
            w=metric[sel]
            i=sel[w.argmin()]
            v[key]=w.min()
            for k in [1,2,3]:v[key+str(k)]=int(sum(w<=k))
            if key=='both':
                assert np.allclose(w,np.maximum(metrics['a'][sel],metrics['b'][sel]))
                assert (w<=1.).sum()==np.sum((metrics['a'][sel]<=1.)&(metrics['b'][sel]<=1.))
            for name,r in zip(KEYS,p[i]):v[key+'_'+name]=r if name!='scenario' else EXAMPLES[int(r)]
            for name in ['x','s','f1','f2','rate1','rate2','bt1','bt2']:v[key+'_'+name]=q[name][i]
            v[key+'_time']=t[i]
        out.append(v)
    h,k,b,w,z,i,j,sc=p.T
    for alt,scenario in co.product(np.unique(h),range(3)):
        take=(h==alt)&(sc==scenario)&(b>=150)&(b<=210)
        a=metrics['both'][take]
        fine.append(dict(id=row.id,alt=alt,scenario=EXAMPLES[scenario],n=len(a),
              best=a.min(),one=int(sum(a<=1.)),two=int(sum(a<=2.)),best_a=metrics['a'][take].min(),best_b=metrics['b'][take].min()))
    return out,fine
def worker(args):
    r,step,digest=args
    g=hashlib.sha256((digest+str(r)+str(step)).encode()).hexdigest()[:20]
    path=WORK/(g+'.json')
    if path.is_file():return json.loads(path.read_text())
    v=measure(r,grid(step))
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(v,default=lambda x:x.item(),allow_nan=False))
    tmp.replace(path)
    return v
def run():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--step',type=int,default=10)
    ap.add_argument('--control',action='store_true')
    arg=ap.parse_args()
    start=time.monotonic();validate()
    data=targets()
    print(len(data),len(grid(arg.step)),flush=True)
    if arg.control:
        q=measure(next(data.itertuples(index=False)),grid(arg.step))
        print('control',q[0][0]['both'],round(time.monotonic()-start,2));return
    data.to_csv(HOME/'points.csv',index=False,float_format='%.9f',lineterminator='\n')
    digest=''.join(hashlib.sha256(f.read_bytes()).hexdigest() for f in [Path(__file__),SOURCE/'terminal.py',SOURCE/'continuation.py',SOURCE/'sat.py',SOURCE/'end_grid.py'])
    args=[(r,arg.step,digest) for r in data.itertuples(index=False,name='Target')]
    # Thread pool with numpy array kernels; avoid pickling namedtuples.
    a=[];b=[]
    with cf.ThreadPoolExecutor(arg.workers) as pool:
        for n,(u,v) in enumerate(pool.map(worker,args),1):
            a.extend(u);b.extend(v)
            if n%5==0:print(n,round(time.monotonic()-start,1),flush=True)
    for name,rows in [('metrics',a),('vertical',b)]:
        v=pd.DataFrame(rows)
        assert v.id.nunique()==len(data)
        v.to_csv(HOME/f'{name}_{arg.step}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    print('done',n,round(time.monotonic()-start,1))
if __name__=='__main__':run()
