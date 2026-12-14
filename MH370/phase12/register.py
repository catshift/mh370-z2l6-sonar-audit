"""Calibrate using grey/ATSB edge only. Score cyan arc, IG and proposals afterwards."""
from geometry import *
from concurrent.futures import ProcessPoolExecutor
from regions import pos
MARKERS={
    'red':(475.,305.),'yellowNW':(364,357),'yellowSW':(291,425),'yellowSE':(383,460),
    'purple':(403,466),'redSE':(405,508),
    'slashA0':(383,337),'slashA1':(402,319),'slashB0':(395,352),'slashB1':(416,332),
    'NW0':(280,379),'NW1':(484,186),'NW2':(504,205),'NW3':(297,397),
    'SE0':(375,490),'SE1':(583,287),'SE2':(604,307),'SE3':(397,514)}
# Choose these parameters on the gray edge. Local & UTM give very similar results.
CENTRAL=('ink',.75,32746,4,0)
def blue_dashes():
    """Blue-green connected components along a wide, hand-read pixel corridor."""
    r,g,b=photo().transpose(2,0,1)
    v=(r<90)&(g>198)&(b>188)&(np.abs(g-b)<38)
    _,_,sizes,c=cv2.connectedComponentsWithStats(v.astype('uint8'),8)
    p=sample([(1,721),(170,582),(312,457),(458,322),(587,194),(729,44),(770,0)])
    d=cKDTree(p).query(c)[0]
    return c[(d<6.)&(sizes[:,-1]>=2)&(sizes[:,-1]<=24)]
def models():
    for tag in [CENTRAL,('manual',.75,32746,4,0),('gray',.75,32746,4,0),
        ('ink',.75,'local',4,0),('ink',.75,3857,4,0),('ink',.75,'degrees',4,0),
        ('ink',.75,32746,3,0),('ink',.75,32746,5,0),('ink',.75,32746,6,0),
        ('ink',.5,32746,4,0),('ink',1.,32746,4,0),('ink',1.5,32746,4,0),
        ('ink',-1.,32746,4,0),('ink',.75,32746,4,-1),('ink',.75,32746,4,1),
        ('ink',.75,32746,4,2)]:
        yield tag
def along(p):
    # split by the projected along-track coordinate, leave both sides out at once
    return np.searchsorted([-460.,-240.,-20.,200.,390.],p[:,0]-p[:,1])
def one(params):
    tag,inputs,part=params
    kind,blur,system,n,alt=inputs
    ob=controls(kind)
    tr=ob[along(ob)!=part]
    test=controls()
    test=test if part<0 else test[along(test)==part]
    a=surface(blur) if blur>0. else outline()
    init=start(n)
    init[0]+=alt*7.;init[1]-=alt*7.;init[2]=1.05 if alt!=2 else 1.0
    w=fit(tr[::3],a,system,n,init)
    ref=map_to_px(a,w,system)
    d=cKDTree(ref).query(test)[0]
    dist=sh.distance(sh.LineString(ref),sh.points(test))
    assert np.max(abs(dist-d))<.3
    def at(p):
        lon,lat=base.ll(*px_to_map(p,w,system).T)
        return np.column_stack([lon,lat,*arc.offset(lon,lat)])
    p=blue_dashes()
    raw=at(p)
    z=at(np.array(list(MARKERS.values())))
    common=dict(tag=tag,kind=kind,blur=blur,system=str(system),n=n,alt=alt,part=part)
    info=dict(**common,ntrain=len(tr[::3]),nhold=len(test),**{'w'+str(k):x for k,x in enumerate(w)},
        med=np.median(dist),p80=np.quantile(dist,.8),p95=np.quantile(dist,.95),mean=np.mean(dist),
        red_diff=np.linalg.norm(w[:2]-MARKERS['red']),arc_mid=np.median(raw[:,3]),
        arc_sd=raw[:,3].std(),arc_delta=np.polyfit(raw[:,2],raw[:,3],1)[0])
    if tag==0 and part<0:
        pd.DataFrame(dict(x=test[:,0],y=test[:,1],km=dist/np.linalg.norm(w[2:]),part=along(test))).to_csv(ROOT/'gray.csv',index=False,float_format='%.5f')
        pd.DataFrame(np.c_[p,raw],columns=['x','y','lon','lat','s','r']).to_csv(ROOT/'dashes.csv',index=False,float_format='%.6f')
    checks=[dict(tag=tag,part=part,name=name,x=x,y=y,lon=lo,lat=la,s=s,r=r) for (name,(x,y)),(lo,la,s,r) in zip(MARKERS.items(),z)]
    return info,checks
def run():
    surface()
    photo()
    jobs=[(tag,j,k) for tag,j in enumerate(models()) for k in range(-1,6)]
    with ProcessPoolExecutor(4) as pool:
        ans=list(pool.map(one,jobs,chunksize=2))
    d=pd.DataFrame(q for q,p in ans)
    y=pd.DataFrame(q for _,p in ans for q in p)
    d.to_csv(ROOT/'registrations.csv',index=False,float_format='%.9f')
    y.to_csv(ROOT/'checks.csv',index=False,float_format='%.7f')
    print(d.query('part<0')[['tag','med','p80','p95','red_diff','arc_mid','arc_sd','arc_delta']].round(2).to_string(index=False))
    print('cv',d.query('part>=0').groupby('tag')['mean'].agg(['min','mean','max']).round(3))
    print('dashes',len(blue_dashes()))
def use(tag=0,part=-1):
    d=pd.read_csv(ROOT/'registrations.csv')
    q=d.loc[(d.tag==tag)&(d.part==part)].iloc[0]
    k=q.system
    return np.array([q['w'+str(j)] for j in range(int(q.n))]),(int(k) if str(k).isnumeric() else k)
if __name__=='__main__':run()
