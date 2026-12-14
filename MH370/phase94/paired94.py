"""Place dispersive test transients in control records only. Re-index delays for counterfactual tests."""
from replay94 import *
import time
def pulse(seed,hz,d):
    r=np.random.default_rng(seed)
    rise=r.uniform(2.,4.5)
    width=8+.004*d
    t=np.arange(round(hz*min(150.,4*width+15.)))/hz
    y=bp(r.standard_normal(len(t)),hz,1.5,8.)*(-np.expm1(-t/rise))*np.exp(-t/width)
    a=np.r_[0.,np.cumsum(y*y)]
    return y/np.sqrt(np.max(a[4*hz:]-a[:-4*hz])/(4*hz))
def inject(v,feat,hz,when,seed,d,snr,full=False):
    # Match the 600-s local feature replacement convention. Also allow recomputing the complete record.
    n=round(hz*when)
    orig=bp(v[max(0,n-120*hz):n+120*hz],hz,1.,min(10.,.425*hz))
    scale=np.median(np.abs(orig-np.median(orig)))*1.4826
    assert scale>0
    t1=max(0.,when-240.) if not full else 0.
    t2=min(8400.,when+360.) if not full else 8400.
    start=round(t1*hz)
    y=v[start:round(t2*hz)].copy()
    pk=pulse(seed,hz,d)
    l=n-start
    assert l>=0 and l+len(pk)<len(y)
    y[l:l+len(pk)]+=scale*snr*pk
    q=prep(y.astype('f'),hz)
    if full:feat[:]=q
    else:
        first=round(2*t1)+240
        v=q[:,240:-200]
        feat[:,first:first+v.shape[1]]=v
def add_day(rawdata,base,valid,seeds,jitter,block,t0,coords,S=6.,full=False):
    tt,d=tau(*coords)
    s=S*np.sqrt(np.median(d)/np.maximum(100.,d))*np.exp(-.00015*(d-np.median(d)))*[1.,1.,1.,.60]
    work=base.copy()
    for j in range(4):
        if valid[j] and j!=block:
            inject(rawdata[j],work[j],ST[j][-1],t0+tt[j]+jitter[j],seeds[j],d[j],s[j],full)
    return np.stack([bank(z) for z in work])
def setup():
    n=mesh()
    a=pd.read_csv(P/'actual.csv.gz')
    z=a[a.group=='timing'][['x','y']].to_numpy()
    u=a[a.group=='GA'][['x','y']].to_numpy()
    e=a[a.group=='end'][['x','y']].to_numpy()
    return n,z,u,e
def draw(k,data,nrep,seed=940370):
    # Deterministic per trial; 25% lost-island rate, 25% in each day.
    n,z,u,e=data
    r=np.random.default_rng(seed+k)
    i=r.integers(93)
    x=n[0][i]+r.uniform(-.25,.25)
    y=n[1][i]+r.uniform(-.25,.25)
    # Pair positions using a common latitude stratum for the two full ranges.
    # The timing grid is uniformly sampled. Edge strata are slightly narrower than those for boxes.
    j=min(len(z)-1,int((i%31+r.uniform())/31*len(z)))
    loc={'box':(x,y),'arc':z[j],'GA':u[r.integers(len(u))],'end':e[k%len(e)]}
    t0=r.uniform(180.,5220.)
    block=int(r.integers(3)) if k%4==0 else -1
    return loc,t0,block,r.uniform(-8.,8.,4),r.integers(1,2**48,4)
def run(nrep=48,S=6.,start=0,end=12,alt=False):
    d=setup()
    meshes={'original':grid(*d[0][:2]),'arc93':arc_grid(93)}
    rows=[];tic=time.perf_counter()
    for ix,day in enumerate(DAYS[1:]):
        if not start<=ix<end:continue
        assert day!='0308'
        base,valid=actual(day)
        waves=[raw(day,j)[0] for j in range(4)]
        for k in range(ix*nrep,(ix+1)*nrep):
            loc,t0,block,jitter,seeds=draw(k,d,nrep)
            ts=t0+np.arange(-150.,151.,2.)
            for src,pt in loc.items():
                b=add_day(waves,base,valid,seeds,jitter,block,t0,pt,S)
                # Direct run or a delay swap on the same trace, at fixed pulse and real noise.
                trials=[(src,'original'),(src,'arc93')]
                if src in ('box','arc'):trials.append(('arc' if src=='box' else 'box','original'))
                for dest,model in trials:
                    x,y=loc[dest]
                    off=None if src==dest else tau(*pt)[0]-tau(x,y)[0]
                    r,_=score(b,valid,meshes[model],ts,off)
                    km=sphere(x,y,r['x'],r['y'])
                    rows.append(dict(k=k,day=day,ns=valid.sum(),S=S,block=block,src=src,dest=dest,model=model,
                       tx=x,ty=y,t0=t0,dist=km,ae=abs(y-r['y']),dt=r['t']-t0,found=r['c']>THRESH,**r))
        print(ix,day,'time',round(time.perf_counter()-tic,1),flush=True)
    return pd.DataFrame(rows)
if __name__=='__main__':
    args=sys.argv[1:]
    nrep=int(args[0]) if args else 48
    assert nrep%4==0
    snr=float(args[1]) if len(args)>1 else 6.
    a=run(nrep,snr)
    print(a.groupby(['src','dest','model']).found.mean().round(3))
    a.to_csv(P94/('paired_'+str(nrep)+'_'+str(snr)+'.csv.gz'),index=False,float_format='%.12g',compression=dict(method='gzip',mtime=0))
