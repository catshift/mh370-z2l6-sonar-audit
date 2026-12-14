"""Fifteen-day relative-dispersion hindcast without fitting drift parameters to outcomes."""
from sim import *
sys.path.insert(0,str(HERE.parent/'phase41'))
from pairs import split
THRESH=pd.read_csv(HERE.parent/'phase41'/'phr_distances.csv').distance.max()
def samples():
    q=pd.read_csv(HERE.parent/'phase41'/'local.csv',parse_dates=['date'])
    sel=q.query("qc and r0<=1 and drogue_state=='both'").copy().reset_index(drop=True)
    assert len(sel)==67 and (sel.depth1==15).all() and (sel.depth2==15).all()
    sel['cluster']=split(sel)
    sel['seq']=np.arange(len(sel))
    for k,(lo,hi,*_) in CASES.items():
        m=sel.date.between(pd.Timestamp(str(lo)),pd.Timestamp(str(hi)))
        sel.loc[m,'campaign']=k
    assert not sel.campaign.isna().any()
    return sel
def methods():
    yield 'adv',0,0,0
    for K in (25,100,250):
        yield f'K{K}',K,0,0
    for form,name in [(1,'E'),(2,'G')]:
        for L in [1,5,20]:yield f'{name}{L}',250,L*1000,form
def crps(t,y):
    m=len(t)
    return np.mean(abs(t-y))-np.dot(t,2*np.arange(m)-(m-1))/(m*m)
def score(points,rec):
    valid=np.isfinite(points[:,0])
    p=points[valid]
    d=dict(valid=len(p),frac=valid.mean())
    if not len(p):return d
    r=np.sort(sep(p))
    obs=rec.r15
    center=np.mean(p[:,:2]+p[:,2:],axis=0)/2
    target=np.array([rec.end_x1+rec.end_x2,rec.end_y1+rec.end_y2])/2
    center_err=G.inv(*center,*target)[2]/1000
    lo,mid,hi=np.quantile(r,[.05,.5,.95])
    other=np.quantile(r,[.01,.99])
    d.update(q05=lo,q50=mid,q95=hi,q01=other[0],q99=other[1],coverage=(lo<=obs<=hi),rank=np.mean(r<obs),
        ma=abs(mid-obs),crps=crps(r,obs),log_crps=crps(np.log(.5+r),np.log(.5+obs)),center_err=center_err,
        p1=np.mean(r<1),p5=np.mean(r<5),p100=np.mean(r>100),pphr=np.mean(r>=THRESH),p150=np.mean(r>150))
    return d
def run(tag,n,step,jitter,filter_method=None,depths=(2.5,15.)):
    sel=samples();start=time.time();rows=[];fields=[]
    for version in (20,23):
        for case,q in sel.groupby('campaign'):
            for depth in depths:
                u,spec,t0=full(case,version,depth)
                fields.append(dict(case=case,product=version,depth=depth,finite=np.isfinite(u).mean(),
                     min=np.nanmin(u),max=np.nanmax(u),sha256=hashlib.sha256(memoryview(u)).hexdigest()))
                for mid,k,l,form in methods():
                    if filter_method and mid not in filter_method:continue
                    m=n if k>0 or jitter>0 else 1
                    if k==0 and jitter>0:m=512
                    rx=[]
                    for r in q.itertuples():
                        t=(r.date-t0).total_seconds()/86400
                        rx.append([r.x1,r.y1,r.x2,r.y2,t,k,l,form,r.seq,jitter])
                    out=coupled(u,spec,rx,m,steps=round(15/step),dt=step)
                    for p,r in zip(out,q.itertuples()):
                        stats=score(p,r)
                        rows.append(dict(product=version,depth=depth,campaign=case,seq=r.seq,cluster=r.cluster,id1=r.id1,id2=r.id2,
                                        date=r.date,r0=r.r0,obs=r.r15,method=mid,draws=m,**stats))
                print(tag,version,case,depth,len(rows),'time',round(time.time()-start,2),flush=True)
    if tag=='base':pd.DataFrame(fields).to_csv(HERE/'fields.csv',index=False,float_format='%.9f')
    b=pd.DataFrame(rows);b.to_csv((CACHE if tag=='smoke' else HERE)/(tag+'.csv.gz'),index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    print(tag,b.frac.min(),len(b),b.draws.sum(),flush=True)
if __name__=='__main__':
    p=sys.argv[1]
    if p=='base':run('base',4096,.25,.001)
    elif p=='exact':run('exact',2048,.25,0.)
    elif p=='half':run('half',2048,.125,.001)
    elif p=='probe':run('smoke',64,.25,.001,['adv','K250'])
    elif p=='refine':
        for divisions in [4,16,64]:
            run('dt%d'%divisions,1024,.25/divisions,.001,['K25','K250','E20','G5'],(15.,))
    else:raise ValueError(p)
