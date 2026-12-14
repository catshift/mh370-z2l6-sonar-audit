"""Continuous pivot time, solved interval by interval. Profile the timing as well as the course change."""
from experiment import *
from scipy.stats import binomtest
from scipy.stats import t as student
from scipy.special import ndtr
TABLE=pd.read_csv(OUTDIR/'draws.csv.gz')
LO=np.r_[U,TT[:5]]+50.
HI=TT[:6]-50.
WIDE=[('base','iid'),('change_2110','iid'),('base','larger'),('base','tail')]
def data(label,kind):
    a,y,x=draws(label,'iid')
    zero=truth(label)[0]
    if kind=='larger':
        a[1:,:5]=zero[:5]+(a[1:,:5]-zero[:5])*(40./29.)
    if kind=='tail':
        a[1:]=zero+student.ppf(ndtr(a[1:]-zero),4)/np.sqrt(2.)
    return a,y,x
def runleg(t,x,y,h,p,j,step=100.,jobs=6):
    a,m,k,frac=p.T
    middle=LO[j]+frac*(HI[j]-LO[j])
    legs=[];keep=[]
    for i,t1 in enumerate(TT):
        if i==j:
            legs.append(pr.leg(middle-45.,a if not legs else 999.,m,h))
            legs.append(pr.leg(middle+45.,999.,m,h,turn=k))
        if i==6:legs.append(pr.leg(SPEED_END,999.,m,h))
        legs.append(pr.leg(t1,a if not legs else 999.,m,h))
        keep.append(len(legs)-1)
    z=pr.run(t,x,y,legs,step=step,jobs=jobs,validate=False)[:,keep]
    alt=z[:,:,9].copy();alt[:,-1]=6.096
    dt,df=n.link(TT,z[:,:,0],z[:,:,1],alt,z[:,:,3],z[:,:,4],state=n.SS,bias=150.)
    return losses(cfg(0),dt-n.BT,df-n.BF),z
def fit_range(obs,null,j,seeds=2,step=100.,iters=15,jobs=6):
    idx,r,l=[v.ravel() for v in np.meshgrid(np.arange(len(obs)),np.arange(seeds),np.arange(len(HGRID)),indexing='ij')]
    lev=HGRID[l]
    t,x,y=[v[l] for v in origins(cfg(0),HGRID)]
    a=null.angle.to_numpy()[idx]
    m=null.mach.to_numpy()[idx]
    # A noisy straight-line fit and independent changes in both senses.
    oa=np.array([0.,-.8,1.,-1.,1.,0.])[r]
    om=np.array([0.,-.05,.015,-.03,.02,-.02])[r]
    k=np.array([-.15,-6.,5.,-8.,8.,-3.])[r]
    f=np.array([.49,.52,.85,.12,.07,.87])[r]
    p0=np.column_stack([a+oa,m+om,k,f])
    def fn(i,p):
        z,_=runleg(t[i],x[i],y[i],lev[i],p,j,step,jobs)
        return z-obs[idx[i]]
    p,sc,_=optimize(fn,p0,[(155.,211.),(.73,.85),(-12.,12.),(0.,1.)],[.0005,.000002,.0005,.00002],iters)
    i=np.flatnonzero(np.r_[True,np.diff(idx)!=0])+np.argmin(sc.reshape(len(obs),-1),1)
    a,m,k,f=p[i].T
    raw,z=runleg(t[i],x[i],y[i],lev[i],p[i],j,step,jobs)
    assert np.allclose(sq(raw-obs),sc[i],atol=1e-6)
    assert not z[:,-1,15].any()
    q=pd.DataFrame(dict(angle=a,mach=m,turn=k,frac=f,pivot=LO[j]+f*(HI[j]-LO[j]),interval=j,
        score=sc[i],alt=lev[i],seed=r[i],lon=z[:,-1,0],south=-z[:,-1,1]))
    return q
def select(obs,x,y,seeds=2,step=90.,iters=15):
    null=estimate(obs,0,seeds=seeds,step=step,iters=iters)
    options=[null.assign(interval=-1,frac=.5)]
    for j in range(6):
        options.append(fit_range(obs,null,j,seeds,step,iters))
    v=pd.concat(options).sort_values('score',kind='stable')
    q=v[~v.index.duplicated()].sort_index().copy()
    q['gain']=null.score-q.score
    q['null_south']=null.south
    q['null_lon']=null.lon
    q['jump']=km(q[['lon','south']].to_numpy(),null[['lon','south']].to_numpy())
    q['error_km']=km([x,y],q[['lon','south']].to_numpy())
    return q,pd.concat(options).rename_axis('ind').reset_index()
def main(test=False):
    k=sha256(Path(__file__).read_bytes()+(OUTDIR/'experiment.py').read_bytes()).hexdigest()[:12]
    groups=[]
    st=time.monotonic()
    for lb,err in WIDE:
        obs,y,x=data(lb,err)
        parts=[]
        for i in range(0,len(obs),64):
            file=CACHE29/f'wide_{k}_{lb}_{err}_{i}.csv'
            if not file.exists():
                f,r=select(obs[i:i+64],x,y)
                f['id']=np.arange(i,i+len(f))
                if not i:print(lb,err,f.iloc[0][['gain','score','interval','pivot','turn','alt','south','lon']].round(4).to_dict(),flush=True)
                if test:return
                f.to_csv(file,index=False)
            parts.append(pd.read_csv(file))
            if i%256==0:print(lb,err,i,round(time.monotonic()-st,1),flush=True)
        q=pd.concat(parts,ignore_index=True)
        assert np.array_equal(q.id.to_numpy(),np.arange(len(obs)))
        if err=='iid':
            old=TABLE[(TABLE.truth==lb)&(TABLE.error=='iid')].sort_values('id')
            q['old_gain']=old.gain.to_numpy()
            q['lost']=q.old_gain-q.gain
            print('largest gap',q.lost.max(),flush=True)
        groups.append(q.assign(truth=lb,error=err))
    a=pd.concat(groups,ignore_index=True)
    put(a,'continuous.csv.gz')
    qa(a)
def qa(a):
    frames=[]
    for lb,err in WIDE:
        obs,y,x=data(lb,err)
        q=a[(a.truth==lb)&(a.error==err)].set_index('id')
        id0=np.r_[0,np.arange(3,N+1,79),abs(q.gain-q.gain.loc[0]).nsmallest(5).index]
        if err=='iid':id0=np.r_[id0,q.lost.nlargest(5).index]
        ids=np.unique(id0)
        fine,r=select(obs[ids],x,y,seeds=6,step=35.,iters=26)
        fine['id']=ids
        fine['diff']=fine.gain.to_numpy()-q.gain.loc[ids].to_numpy()
        if not len(frames):
            put(r[r.ind==0],'intervals.csv')
            print('best fine',fine.iloc[0].to_dict(),flush=True)
        frames.append(fine.assign(truth=lb,error=err))
    f=pd.concat(frames,ignore_index=True)
    put(f,'continuous_check.csv')
    print('max change',abs(f['diff']).max(),flush=True)
def report():
    a=pd.read_csv(OUTDIR/'continuous.csv.gz')
    f=pd.read_csv(OUTDIR/'continuous_check.csv')
    threshold=a.iloc[0].gain
    rows=[]
    for lb,err in WIDE:
        q=a[(a.truth==lb)&(a.error==err)&(a.id>0)]
        for pad in [-.10,0.,.10]:
            nn=int((q.gain>=threshold+pad).sum())
            iv=binomtest(nn,len(q)).proportion_ci()
            rows.append(dict(truth=lb,error=err,cut=threshold+pad,n=len(q),hits=nn,rate=nn/len(q),low=iv.low,high=iv.high,
                    med_gain=q.gain.median(),med_error=q.error_km.median(),lost=q.lost.max()))
    r=pd.DataFrame(rows)
    put(r,'wide_rates.csv')
    print(r.iloc[1::3].round(4))
if __name__=='__main__':
    if 'qa' in sys.argv:qa(pd.read_csv(OUTDIR/'continuous.csv.gz'))
    elif 'report' not in sys.argv:main('test' in sys.argv)
    if 'test' not in sys.argv:report()
