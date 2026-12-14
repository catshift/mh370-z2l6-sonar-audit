"""Positive, negative, and nuisance controls for interpreting JPEG colour offsets."""
from moments import *
def inject(seed,shift,mode,texture=False,level=1):
    # dimensionless intensity levels. Positive shift translates low-frequency spectral scene west.
    rng=np.random.default_rng(seed)
    y,x=np.mgrid[-29:30,-29:30].astype('f4')
    t=rng.uniform(0,np.pi)
    major=rng.uniform(4.5,8);minor=rng.uniform(2.8,5)
    x0,y0=rng.uniform(-.4,.4,2)
    def body(offset):
        dx=x+offset-x0
        dy=y-y0
        u=(dx*np.cos(t)+dy*np.sin(t))/major
        v=(dy*np.cos(t)-dx*np.sin(t))/minor
        return np.clip((1.2-u*u-v*v)*1.9,0,1)
    def blur(z,sigma):
        return cv2.GaussianBlur(z.astype('f4'),(0,0),sigma)
    water=rng.normal(0,8,x.shape)+blur(rng.normal(0,35,x.shape),1.7)
    base=np.array([62,54,41])+water[:,:,None]
    body0=body(0);body1=body(shift)
    target=level*rng.uniform(178,212)
    pan=blur(53+water+target*body0,.85)
    # Add inhomogeneous but isoluminant object colour. Perturbation uses the same shape on each trial.
    tint=np.clip((x+shift)/major,-.8,.8)*35*float(texture)
    delta=target+np.array([-13,-1,14])+tint[:,:,None]*np.array([1.,0.,-1.])
    ms=blur(base+delta*body1[:,:,None],2.4)
    g=lum(ms)
    if mode=='add':mix=ms+(pan-g)[:,:,None]
    elif mode=='ratio':mix=ms*(pan/np.maximum(g,2))[:,:,None]
    elif mode=='detail':mix=ms+(pan-blur(pan,2.4))[:,:,None]
    else:raise ValueError(mode)
    # mock screenshot with random JPEG block alignment
    k,l=rng.integers(0,8,2)
    quality=int(rng.choice([78,88,94]))
    z=np.rint(mix.clip(0,255)).astype('u1')[k:,l:,::-1]
    _,data=cv2.imencode('.jpg',z,[cv2.IMWRITE_JPEG_QUALITY,quality])
    a=cv2.imdecode(data,cv2.IMREAD_COLOR)[:,:,::-1]
    return a[14-k:45-k,14-l:45-l],quality
def run():
    rows=[]
    for i in range(120):
        for mode in ['add','ratio','detail']:
            for shift,texture,level in [(0,0,1),(1,0,1),(2,0,1),(4,0,1),(0,1,1),(-2,0,1),(0,0,.55),(2,0,.55)]:
                a,q=inject(51000+i,shift,mode,texture,level)
                p=measure(a);m=offset(a,12,0)
                rows.append(dict(i=i,mode=mode,shift=shift,tint=texture,level=level,q=q,
                              **p,**{k:v for k,v in m.items() if k.startswith(('br','log'))}))
    a=pd.DataFrame(rows)
    a.to_csv(HERE/'injections.csv.gz',index=False,float_format='%.6f',compression={'method':'gzip','mtime':0})
    z=[]
    for keys,b in a.groupby(['mode','shift','tint','level']):
        mode,shift,tex,lev=keys
        t=dict(mode=mode,shift=shift,tint=tex,level=lev,n=len(b),clip=b.clip_hi.mean(),
               edge=b.br_boundary.mean(),west=(b.br_x<0).mean(),west05=(b.br_x<-.5).mean())
        for x,y in [('br_x','br_y'),('log_x','log_y'),('br_dx','br_dy'),('log_dx','log_dy')]:
            t[x]=b[x].median()
            t[x+'_p10']=b[x].quantile(.1);t[x+'_p90']=b[x].quantile(.9)
            t[x+'_error']=np.median(np.hypot(b[x]+shift,b[y]))
        z.append(t)
    t=pd.DataFrame(z)
    t.to_csv(HERE/'recovered.csv',float_format='%.7f',index=False)
    print(t.query("level==1")[['mode','shift','tint','clip','edge','west05','br_x','log_x','br_dx','br_x_error']].round(2).to_string(index=False))
if __name__=='__main__':run()
