"""Counterfactual image scaling. What remains if the earlier edition is just resized?
Not an analysis of acoustic intensity. Never infer surveyed area from these widths.
"""
from seams import *
from known import ships
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
# Controls in U10 pixel coordinates. All share the centrally drawn leg partitions.
CONTROLS={
    'SW_bar':((232,296),(258,324)), 'NE_bar':((374,157),(403,186)),
    'SE_bar':((290,357),(310,376))}
def tests():
    u=np.arange(-80,80.1)/20.
    v=np.arange(-75,75.1)/20.
    section=grid('B',u[:,None],v[None,:]-1.4)
    out=dict(seam=section,B_border=grid('B',u[:,None],v[None,:]+6.),A_border=grid('A',u[:,None],v[None,:]-9.))
    for k,a in CONTROLS.items():
        p,q=to_ground(np.asarray(a,float),10)
        e=(q-p)/np.linalg.norm(q-p);normal=np.array([e[1],-e[0]])
        out[k]=(p+q)*.5+u[:,None,None]*e+v[None,:,None]*normal
    return v,out
def statistics(v,d):
    # Central region +/-2 km. End shelves at +/-2.5-3.75 km.
    good=abs(v)<=2.
    left=d[v<=-2.5].mean();right=d[v>=2.5].mean()
    baseline=.5*(left+right)
    return dict(left=left,right=right,minimum=np.min(d[good]),y=v[good][np.argmin(d[good])],
             depth=baseline-np.min(d[good]),mass=np.trapezoid(baseline-d[good],x=v[good]))
def compare():
    v,controls=tests()
    rows=[]
    for n in [6,7,8,9,10,11,13,18]:
        xy={k:to_pixels(g,n) for k,g in controls.items()}
        def add(p,sig,source,shift):
            for k,h in xy.items():
                data=np.median(tone(sample_pixels(p,h),'main'),axis=0)
                rows.append(dict(n=n,feature=k,source=source,sigma=sig,shift=shift,**statistics(v,data)))
        add(pic(n),0,n,0)
        if n not in [10,11,18]:continue
        # Rescale U9 onto each target raster after optional Gaussian blur.
        # Evaluate output-grid subpixel alignment errors along the main line normal.
        y,x=np.indices(pic(n).shape[:2],dtype=float)
        step=to_pixels(grid('B',np.array([0.,0.]),np.array([0.,1.])),n)
        direction=(step[1]-step[0])
        link=warp(9)@np.linalg.inv(np.vstack([warp(n),[0,0,1]]))
        for sig in [0.,.3,.5,.65,.8,1.,1.25,1.5,2.,3.,4.]:
            q=pic(9).astype('float32')
            if sig:q=gaussian_filter(q,(sig,sig,0))
            for delta in [-.5,0.,.5]:
                p=move(np.stack([x,y],axis=-1)+delta*direction,link)
                g=cv2.remap(q,p.astype('float32'),None,cv2.INTER_LINEAR)
                add(g,sig,9,delta)
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'resize.csv',index=False,float_format='%.7f')
    res=[]
    for n in [10,11,18]:
        cols=list(CONTROLS.keys())
        t=a[a.n==n]
        truth=t[t.source==n].set_index('feature')
        sim=t[t.source==9]
        for (sig,dx),s in sim.groupby(['sigma','shift']):
            z=s.set_index('feature')
            e=np.sqrt(((z.loc[cols,'depth']-truth.loc[cols,'depth'])**2).mean())
            r=np.sqrt(((z.loc[cols,'mass']-truth.loc[cols,'mass'])**2).mean())
            res.append(dict(n=n,sig=sig,dx=dx,stroke=e,area=r,depth=z.loc['seam','depth'],mass=z.loc['seam','mass'],
                         actual_depth=truth.loc['seam','depth'],actual_mass=truth.loc['seam','mass']))
    d=pd.DataFrame(res);d.to_csv(ROOT/'control_blur.csv',index=False,float_format='%.6f')
    print(a[a.n==a.source].pivot(index='n',columns='feature',values='depth').round(2).to_string())
    print(d.query("n==10 and dx==0").round(3).to_string(index=False))
def retro():
    rows=[]
    a=ships()
    cutoff=pd.to_datetime('2018-01-28T23:59:59Z')+pd.to_timedelta(np.arange(18)*7,unit='D')
    for k,offset in [('A',0.),('B',0.),('B',-1.4)]:
        for model in o.models2() if not offset else ['terrain']:
            c,e,w,l=prism(k,model)
            g=sh.LineString([c+offset*w-l/2*e,c+offset*w+l/2*e])
            dist=sh.distance(g,sh.points(*base.xy(a.lon.values,a.lat.values)))
            for j,t in enumerate(cutoff,1):
                m=(a.utc<=t)&(a.utc>t-pd.Timedelta('7D'))
                if not m.any():continue
                q=dist[m]
                rows.append(dict(k=k,offset=offset,model=model,n=j,week_end=t.date(),fixes=m.sum(),
                            nearest=q.min(),within2=sum(q<=2.),within5=sum(q<=5.),within10=sum(q<=10.)))
    pd.DataFrame(rows).to_csv(ROOT/'historical.csv',index=False,float_format='%.5f')
if __name__=='__main__':compare();retro()
