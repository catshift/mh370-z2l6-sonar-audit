"""Local polarity-invariant paired edge test. This is an exploratory post-hoc variant."""
from sections import *
seen=['B0092','B0086','B0195','B0047','B0014','B0056','B0046','B0094','B0180']
# 5 m across, 20 m along track. Exclude the central 1.6 km completely.
U=np.arange(-2100.,2100.1,5.)
V=np.r_[np.arange(-2800.,-799.,20.),np.arange(800.,2801.,20.)]
ANGLES=np.arange(-5.,5.1,.5)
def inputs(f,p,q):
    cx=(p.cx+q.cx)*.5;cy=(p.cy+q.cy)*.5
    normal=(p.normal+q.normal)*.5
    mx,my=scales(cy)
    sn,cs=np.sin(np.deg2rad(normal)),np.cos(np.deg2rad(normal))
    x=cx+(sn*U[None,:]-cs*V[:,None])/mx
    y=cy+(cs*U[None,:]+sn*V[:,None])/my
    val=look(f,x,y).astype('f4')
    # Compare means over 30 m per side. Require ±50 m to be unmasked in the raw grid.
    from scipy.ndimage import uniform_filter1d
    m=uniform_filter1d(val,size=6,axis=1)
    diff=np.abs(np.roll(m,3,axis=1)-np.roll(m,-3,axis=1))
    valid=minimum_filter1d(val,size=21,axis=1,mode='constant')>0.
    return diff,valid
def profiles2(g,valid):
    # Straight line stack at each tilt. Same slope for both edges.
    idx=np.arange(len(U))
    n=len(V)//2
    stacks=[]
    for angle in ANGLES:
        u=(idx[None,:]+np.rint(np.tan(np.deg2rad(angle))*V[:,None]/5)).astype('i')
        ok=(u>=0)&(u<len(U))
        u=u.clip(0,len(U)-1)
        j=np.arange(len(V))[:,None]
        v=valid[j,u]&ok
        a=g[j,u]*v
        parts=[]
        for s in [slice(None),slice(0,n),slice(n,None)]:
            count=v[s].sum(0)
            mean=a[s].sum(0)/np.maximum(1,count)
            validline=count>=len(a[s])*.45
            smooth=gaussian_filter1d(mean,1.6)
            parts.append(np.where(validline,smooth,np.nan))
        stacks.append(parts)
    return np.array(stacks)
def best(stacks,delta,width,number):
    # Evaluation centers every five metres, half-widths every five metres.
    offset,target=number,delta
    a=np.arange(width[0]//10,width[1]//10+1)
    i=np.where(abs(U-delta)<=975)[0]
    v=stacks[:,number]
    left=v[:,i[:,None]-a[None,:]]
    right=v[:,i[:,None]+a[None,:]]
    values=np.minimum(left,right)
    if not np.isfinite(values).any():return dict(pred=np.nan,tilt=np.nan,width=np.nan,strength=np.nan)
    k,j,h=np.unravel_index(np.nanargmax(values),values.shape)
    return dict(pred=U[i[j]],tilt=ANGLES[k],width=10*a[h],strength=values[k,j,h])
def run():
    q=pd.read_csv(ROOT/'pairs.csv').sort_values('lo')
    a=pd.read_csv(ROOT/'shapes.csv.gz').set_index('id')
    rows=[]
    with gd.rio.Env(GDAL_CACHEMAX=460000000),ExitStack() as stack:
        files=opens(stack)
        for n,p in enumerate(q.itertuples()):
            if p.pair_source=='mixed':continue
            stack2=profiles2(*inputs(files[p.pair_source],a.loc[p.lo],a.loc[p.hi]))
            primary=50*((n%15)-7)
            fixed=dict(lo=p.lo,hi=p.hi,source=p.pair_source,shown=p.lo in seen,mid=p.r*1852.,
                   nominal=600<=p.separation<=850,minimum=p.min_rad,separation=p.separation)
            for method,delta,width,number in [('both',primary,(220,560),0),('straight',0,(220,560),0),
                 ('broad',primary,(150,700),0),('sw',primary,(220,560),1),('ne',primary,(220,560),2)]:
                rows.append(dict(**fixed,method=method,center=delta,**best(stack2,delta,width,number)))
    d=pd.DataFrame(rows)
    d.to_csv(ROOT/'edge_test.csv',index=False,float_format='%.6f')
    out=[]
    for (src,nom,mode),v in d.groupby(['source','nominal','method']):
        for sample,g in [('all',v),('unseen',v[~v.shown])]:
            if not len(g):continue
            x=dict(source=src,nominal=nom,method=mode,scope=sample,n=len(g),complete=g.pred.notna().sum(),median=g.pred.abs().median())
            for w in [50,100,200]:
                x[f'n{w}']=(g.pred.abs()<=w).sum()
                c=np.array([(abs(g.pred-k)<=w).sum() for k in range(-800,801,100) if abs(k)>=200])
                x[f'avg{w}']=c.mean();x[f'max{w}']=c.max()
            out.append(x)
    a=pd.DataFrame(out)
    a.to_csv(ROOT/'edge_control.csv',index=False,float_format='%.7f')
    print(a.query('source=="Go" and nominal')[['scope','method','n','complete','median','n50','n100','n200','avg100','max100']].round(2).to_string(index=False))
    print(d.query('shown and method=="both"')[['source','lo','hi','pred','tilt','width']].to_string(index=False))
if __name__=='__main__':run()
