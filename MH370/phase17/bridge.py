"""Constrained retrodiction to UTC 00:10:59.928. No aerodynamic reconstruction."""
from invert import *
T=22259.928
assert co.TS[5]==T and co.BT[5]==18040. and co.BF[5]==252.
GAP=co.T1-T
TEST='B0006 B0007 B0010 B0011 B0014 B0025 B0070 B0086 B0106 B0001 west1a west1b east1 slope34 slashA10 slashB10 weekB'.split()
def reverse_leg(lon,lat,course,v,v0,angle,n=6,dur=120.):
    """End course is the bearing of the final velocity. Integrate backwards.
    angle positive clockwise = forward change relative to parallel transport.
    """
    x,y,a=lon,lat,course
    if angle:
        dt=dur/n
        for i in range(n):
            speed=v+(v0-v)*((i+.5)/n)
            x,y,a=G.fwd(x,y,a+180.-angle/(2*n),dt*co.KTS*speed)
            a=a-angle/(2*n)
        return G.fwd(x,y,a+180.,(GAP-dur)*co.KTS*v0)
    return G.fwd(x,y,a+180.,co.KTS*(v0*(GAP-dur)+dur*.5*(v0+v)))
def links(x,y,a,v,h):
    u,b=co.uv(v,a)
    bt,bf=co.link(T,x,y,h,u,b)
    return bt-18040.,bf-252.
def maskcalc(params,q):
    k1=abs(q['bt1']-18400.)/62.
    k2=(abs(q['bt2']-18395.)+15.)/43.
    return np.maximum(k1,k2)
def testsite(row,step=5,angle_step=0,dur=120.,n=6):
    params=grid(step)
    q,t,d,it=solve(row.lon,row.south,params)
    end=maskcalc(params,q)
    sel=np.flatnonzero(end<=2.+1.e-10)
    names=['any','south11','bothSouth','mid','midBoth','steady','sameSpeed']
    if angle_step:names+=['delta30','delta60','delta90','delta120','delta150','delta180']
    modes=[0]+[k for b in range(angle_step or 181,181,angle_step or 1) for k in (-b,b)]
    out={name:dict(id=row.id,group=name,tested=len(params),eligible=len(sel),step=step,turn_step=angle_step,dur=dur,
                   passed1=0,passed2=0,left=0,smallest1=np.nan,smallest2=np.nan) for name in names}
    if not len(sel):return list(out.values())
    p=params[sel];h,k,b,w,z,e1,e2,c=p.T
    rr=end[sel]
    # One additional case retaining the final groundspeed where it is not one of the three speeds.
    last=(k!=350.)&(k!=430.)&(k!=500.)
    I=np.arange(len(sel))
    keys=np.r_[I,I,I,I[last]]
    speeds=np.r_[k*0+350.,k*0+430.,k*0+500.,k[last]]
    xx,yy=q['x'][sel][keys],-q['s'][sel][keys]
    g=co.KTS
    for da in modes:
        x,y,a=reverse_leg(xx,yy,b[keys],k[keys],speeds,da,n,dur)
        a=a%360.
        south=(a>=150.)&(a<=210.)
        end_south=(b[keys]>=150.)&(b[keys]<=210.)
        base=(c[keys]!=2.)
        mid=(h[keys]==6.096)&base
        ok={'any':np.ones(len(keys),bool),'south11':south,'bothSouth':south&end_south,'mid':mid,'midBoth':mid&south&end_south,
            'steady':base,'sameSpeed':speeds==k[keys]}
        if angle_step:ok.update({f'delta{r}':south&(abs(da)<=r) for r in [30,60,90,120,150,180]})
        for alt in [9.144,10.668,12.192]:
            possible=h[keys]<=alt
            bt,bf=links(x,y,a,speeds,alt)
            mx=np.maximum.reduce([rr[keys],abs(bt)/29.,abs(bf)/7.])
            for key,flag in ok.items():
                v=flag&possible
                ids=np.flatnonzero(v)
                if not len(ids):continue
                row0=out[key]
                row0['left']+=len(ids)
                subset=mx[ids]
                low=ids[subset.argmin()]
                for threshold in (1,2):
                    count=int(np.count_nonzero(subset<=threshold))
                    row0['passed'+str(threshold)]+=count
                    name='smallest'+str(threshold)
                    if count and np.isnan(row0[name]):row0[name]=abs(da)
                if row0.get('best',np.inf)<=mx[low]:continue
                j=keys[low];idx=sel[j]
                row0.update(best=mx[low],idx=int(idx),res_t=bt[low],res_f=bf[low],az=a[low],v0=speeds[low],h0=alt,
                      angle=da,lon11=x[low],lat11=y[low],time=t[idx],last=rr[j])
                for field in ['x','s','bt1','bt2','rate1','rate2','h2']:row0[field]=q[field][idx]
                for field,val in zip(KEYS,p[j]):row0[field]=val if field!='scenario' else EXAMPLES[int(val)]
    return list(out.values())
def work(arg):
    q,mode,digest=arg
    f=WORK/('link_'+hashlib.sha256((str(q)+str(mode)+digest).encode()).hexdigest()[:22]+'.json')
    if f.is_file():return json.loads(f.read_text())
    kwargs={'direct':{},'bend':dict(step=10,angle_step=15),'slowbend':dict(step=10,angle_step=15,dur=240.),'finebend':dict(step=5,angle_step=15)}[mode]
    a=testsite(q,**kwargs)
    f.write_text(json.dumps(a,default=lambda x:x.item()))
    return a
def run(mode):
    stamp=time.monotonic()
    d=targets()
    if mode!='direct':
        d=d[d.id.isin(TEST)]
        assert len(d)==len(TEST)
    sha=''.join(hashlib.sha256(f.read_bytes()).hexdigest() for f in [Path(__file__),HOME/'invert.py',SOURCE/'terminal.py',SOURCE/'continuation.py',SOURCE/'sat.py'])
    g=[];tasks=[(r,mode,sha) for r in d.itertuples(index=False)]
    with cf.ThreadPoolExecutor(5) as pool:
        for n,vals in enumerate(pool.map(work,tasks),1):
            g.extend(vals)
            if n%4==0 or mode!='direct':print(mode,n,round(time.monotonic()-stamp,1),flush=True)
    a=pd.DataFrame(g)
    assert a.id.nunique()==len(d)
    assert (a.passed1<=a.passed2).all() and (a.passed2<=a.left).all()
    assert (a.best.le(1.)==a.passed1.gt(0)).all()
    a.to_csv(HOME/f'bridge_{mode}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    print('finished',mode,len(a),round(time.monotonic()-stamp,1),flush=True)
if __name__=='__main__':
    for m in sys.argv[1:] or ['direct','bend']:run(m)
