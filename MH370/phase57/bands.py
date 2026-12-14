"""Compare three cross-track estimators with a contact-range permutation and a phase null."""
from curtain import *
from scipy.ndimage import uniform_filter1d,gaussian_filter1d
OPEN=[0,2,4,6,7,10,12,15,19,23,27]
METHODS=['edge','strip','mirror']
def curve(strip,jj,adjust):
    mid=strip.shape[1]//2
    n=len(jj)
    xx=np.arange(-360,361)[None,:]+mid
    shift=np.rint((strip.shape[0]//2-jj)*np.tan(np.deg2rad(adjust))).astype(int)
    q=strip[jj[:,None],xx+shift[:,None]]
    ok=np.isfinite(q)
    z=np.log1p(np.nan_to_num(q).clip(0,210))/4.
    dx=np.abs(np.roll(z,1,axis=1)-np.roll(z,-1,axis=1))*5
    dy=np.abs(np.roll(z,1,axis=0)-np.roll(z,-1,axis=0))*5
    good=ok&np.roll(ok,1,1)&np.roll(ok,-1,1)&np.roll(ok,1,0)&np.roll(ok,-1,0)
    q=np.stack([z,dx.clip(0,1.4),dy.clip(0,1.4)])
    count=good.sum(0)
    value=(q*good[None,:,:]).sum(1)/np.maximum(count[None,:],1)
    mask=count>=.70*n
    for row in value:
        if mask.any():row[~mask]=np.interp(np.flatnonzero(~mask),np.flatnonzero(mask),row[mask])
        row-=np.median(row)
        row/=max(.017,np.percentile(abs(row),85))
    return value,mask
def scores(curve,mask):
    ix=np.arange(120,601)
    def mean(n):return uniform_filter1d(curve,size=n,axis=1)
    ok=uniform_filter1d(mask.astype(float),size=201)>.95
    tr=mean(12)
    grad=np.roll(tr,-6,axis=1)-np.roll(tr,6,axis=1)
    mid=mean(29)
    w=np.arange(20,56)[:,None]
    a=grad[:,ix-w];b=grad[:,ix+w]
    edge=np.sum(np.maximum(-a*b,0),axis=0)
    # Outer samples compare with the centre of a candidate band.
    left=mid[:,ix-w-19];right=mid[:,ix+w+19]
    strip=np.sum(np.maximum((mid[:,None,ix]-left)*(mid[:,None,ix]-right),0),axis=0)
    smooth=gaussian_filter1d(curve,sigma=2.,axis=1)
    k=2*np.arange(2,38)[:,None]
    u=smooth[:,ix-k];v=smooth[:,ix+k]
    u-=u.mean(1,keepdims=True);v-=v.mean(1,keepdims=True)
    mirror=np.maximum(0,np.mean(u*v,(0,1)))
    a=np.stack([np.max(edge,axis=0),np.max(strip,axis=0),mirror])
    a[:,~ok[ix]]=-1
    width=np.vstack([(edge.argmax(0)+20)*10,(strip.argmax(0)+20)*10,np.zeros(len(ix))])
    return a,width
def predict(v,r,half=500):
    jj=np.arange(len(v)//2-half//5,len(v)//2+half//5+1)
    q=[];ws=[];adj=[0,-3,3,-6,6]
    for ang in adj:
        a,b=scores(*curve(v,jj,ang))
        q.append(a);ws.append(b)
    q=np.array(q);ws=np.array(ws)
    for i,m in enumerate(METHODS):
        k,j=np.unravel_index(q[:,i,:].argmax(),q[:,i,:].shape)
        p=5*(j-240)
        yield dict(method=m,est=p,width=ws[k,i,j],shear=adj[k],peak=q[k,i,j],error=abs(abs(p)-r.record),
                nominal=((p+850)%1700)-850)
def retrieve():
    v=targets57()
    rows=[]
    with rio.open(data.tif('Tow')) as f:
        for j,r in v.iterrows():
            scene=read_scene(f,r.x,r.y)
            for key,course in [('recorded',r.course),('fixed',53.)]:
                a=rotate(scene,course,A=620,B=2100)
                for row in predict(a,r):
                    rows.append(dict(ix=j,seen=j in OPEN,name=r.ref,x=r.x,y=r.y,course=course,record=r.record,
                        mode=key,coverage=np.isfinite(a).mean(),**row))
    d=pd.DataFrame(rows)
    d.to_csv(P57/'bands.csv',index=False,float_format='%.7f')
    return d
def cycle(x):return np.abs((x+850)%1700-850)
def evaluate(d):
    out=[]
    for (mode,m),a in d[d.record.notna()].groupby(['mode','method']):
        for scope,sub in [('all',a),('preview',a[a.seen]),('remaining',a[~a.seen])]:
            v=sub[sub.peak>0]
            p,r=v.est.to_numpy(),v.record.to_numpy()
            e=abs(abs(p)-r)
            rng=np.random.default_rng(7816)
            u=r[rng.uniform(size=(9999,len(v))).argsort(axis=1)]
            sim=abs(abs(p)[None,:]-u)
            med=np.median(sim,1)
            err=np.minimum(cycle(p-r),cycle(p+r))
            c=p[None,:]+rng.uniform(-850,850,size=sim.shape)
            delta=np.minimum(cycle(c-r),cycle(c+r))
            out.append(dict(mode=mode,method=m,sample=scope,total=len(sub),n=len(v),med=np.median(e),mad=e.mean(),n50=(e<=50).sum(),
                       n100=(e<=100).sum(),n200=(e<=200).sum(),perm_med=np.median(med),
                       p_med=(np.sum(med<=np.median(e))+1)/10000,
                       perm100=np.mean(np.sum(sim<=100,axis=1)),p100=(np.sum(np.sum(sim<=100,axis=1)>=(e<=100).sum())+1)/10000,
                       cyc_med=np.median(err),cyc100=(err<=100).sum(),shift100=np.mean(np.sum(delta<=100,axis=1)),
                       p_shift=(np.sum(np.median(delta,1)<=np.median(err))+1)/10000))
    b=pd.DataFrame(out);b.to_csv(P57/'accuracy.csv',index=False,float_format='%.7f')
    print(b[b['sample']!='preview'][['mode','method','sample','n','med','n100','perm_med','p_med','perm100','p100','cyc_med','p_shift']].round(3).to_string(index=False))
    print(d[(d['mode']=='recorded')&d.record.isna()][['name','method','est','width','shear','peak']].round(3).to_string(index=False))
if __name__=='__main__':evaluate(pd.read_csv(P57/'bands.csv') if 'offline' in sys.argv else retrieve())
