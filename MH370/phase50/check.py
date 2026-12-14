"""Independent local tangent samples, WGS84 distance and spatial persistence by radius."""
from patchview import *
def selected():
    d=pd.read_csv(OUT/'ranking.csv')
    for m,l in [('dark','D'),('low32','L'),('single','S'),('double','P')]:
        for r in d[d.metric==m].itertuples():
            yield f'{l}{r.rank:02d}',r.x,r.y
    yield from load_sites()
def check():
    rows=[]
    R=1100
    a=np.arange(-R+2.5,R,5)
    seen={}
    for name,x,y in selected():
        if (x,y) not in seen:
            v=fresh(x,y,R)
            e,n=data.scales(y)
            lon,lat=np.meshgrid(x+a/e,y-a/n)
            dist=G.inv(np.full_like(lon,x),np.full_like(lon,y),lon,lat)[2]
            views=np.stack([v[l] for l in LABEL])
            valid=np.isfinite(views);count=valid.sum(0)
            weak=views<=np.array([25,15,25])[:,None,None]
            dark=(count==weak.sum(0))&(count>0)
            dark32=((views<=32).sum(0)==count)&(count>0)
            multi=count>=2
            edt=distance_transform_edt(np.pad(dark,1))[1:-1,1:-1]*5
            seen[x,y]=[]
            for r in (250,500,1000):
                circle=dist<=r
                mask=circle&(count>0)
                def prop(z):return np.mean(z[mask]) if mask.any() else np.nan
                u=dict(x=x,y=y,r=r,n=circle.sum(),usable=mask.sum()/circle.sum(),
                        dark=prop(dark),single=prop(dark&~multi),double=prop(dark&multi),low32=prop(dark32),
                        tow=prop(weak[0]),multi=prop(multi),auv=prop(valid[1]),
                        zero=prop((views[0]==0)&dark),other=prop(dark&(views[0]>0)),
                        max_min=float(np.max(np.where(circle,np.minimum(edt,r-dist),0))),
                        bed=-np.nanmedian(v['depth'][mask]),mb=np.nanmedian(v['mb'][mask]))
                for k,z in v.items():
                    ok=mask&np.isfinite(z)
                    if ok.any():
                        u[k+'_q10'],u[k+'_q50'],u[k+'_q90']=np.percentile(z[ok],[10,50,90])
                seen[x,y].append(u)
        rows.extend(dict(tag=name,**q) for q in seen[x,y])
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'local.csv',float_format='%.8f',index=False)
    b=d[(d.r==1000)&d.tag.str.startswith('D')]
    t=pd.read_csv(OUT/'ranking.csv').head(10)
    assert (np.abs(b.dark.to_numpy()-t.dark.to_numpy())<.025).all()
    print(b[['tag','dark','single','low32','zero','max_min','bed','mb','Tow_q10','Tow_q90']].round(4).to_string(index=False))
if __name__=='__main__':check()
