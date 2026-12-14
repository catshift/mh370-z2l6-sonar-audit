"""Within-screen sea-peak comparisons. No inversion of display colors into reflectance."""
from ties import *
from scipy.ndimage import distance_transform_edt
import netCDF4 as nc
from scipy.interpolate import RegularGridInterpolator
@lru_cache()
def weather():
    d=pd.read_csv(HERE.parent/'phase38'/'passes.csv')
    d=d.query("tle==20140331 and off<20").set_index('scene')
    assert len(d)==4
    path=HERE.parent/'phase5'/'.cache'/'march'/'sea-2014-03-20-2014-03-25.nc'
    with nc.Dataset(path) as s:
        t=s['time']
        u=np.asarray([nc.date2num(pd.Timestamp(tt).to_pydatetime(),units=t.units) for tt in d.time])
        for k in ('uuss','vuss','uwnd','vwnd'):
            z=RegularGridInterpolator((t[:],s['latitude'][:],s['longitude'][:]),s[k][:])
            d[k]=z(np.column_stack((u,d.y,d.x)))
    for x,y,name in [('uwnd','vwnd','wind'),('uuss','vuss','stokes')]:
        d[name+'_speed']=np.hypot(d[x],d[y])
        d[name+'_to']=np.degrees(np.arctan2(d[x],d[y]))%360
    d.to_csv(HERE/'environment.csv',float_format='%.8f')
    return d
def background(n):
    r=records()[n]
    valid=exclusion(r,0,11)
    valid[max(0,r.T-4):r.B+5,max(0,r.L-4):r.R+5]=False
    blank=valid.copy()
    valid[r.T+3:r.B-2,r.L+3:r.R-2]=True
    # Exclude other catalogued targets in the overlapping screenshots from the background.
    for v in links().itertuples():
        if n==v.a:x,y=origin(v.b)-[v.dx,v.dy]
        elif n==v.b:x,y=origin(v.a)+[v.dx,v.dy]
        else:continue
        x,y=int(x),int(y)
        blank[max(0,y-30):max(0,y+31),max(0,x-30):max(0,x+31)]=False
    return valid,blank
@lru_cache()
def links():return pd.read_csv(HERE/'texture.csv').dropna(subset=['udeg'])
def centers(n,gray,valid,blank):
    r=records()[n]
    a=cv2.GaussianBlur(gray,(0,0),2.)
    y,x=np.indices(a.shape)
    u,v=origin(n)
    central=(x-u)**2+(y-v)**2<=(.32*min(r.w,r.h))**2
    y0,x0=np.unravel_index(np.argmax(np.where(central,a,-1)),a.shape)
    # A 16 pixel guard around all UI elements, red marks, other labels, borders.
    allowed=distance_transform_edt(np.pad(blank,1))[1:-1,1:-1]>16
    # Circular non-maximum suppression.
    k=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(31,31))
    cand=allowed&(a>=cv2.dilate(a,k))
    j,i=np.where(cand)
    assert np.all((i-x0)**2+(j-y0)**2>=15**2)
    return x0,y0,i,j
def surround(g,b,x,y):
    rx0=max(0,x-45);ry0=max(0,y-45);rx1=min(x+46,g.shape[1]);ry1=min(y+46,g.shape[0])
    t=np.s_[ry0:ry1,rx0:rx1]
    j,i=np.ogrid[ry0-y:ry1-y,rx0-x:rx1-x]
    m=((i*i+j*j)>=25**2)&((i*i+j*j)<=45**2)&b[t]
    a=g[t][m]
    if len(a)<200:return np.nan,np.nan,len(a)
    med=np.median(a)
    return med,np.median(abs(a-med))/.67449,len(a)
def peak(g,b,x,y):
    bg,mad,N=surround(g,b,x,y)
    i,j=np.mgrid[-2:3,-2:3]
    lum=np.mean(g[y+i,x+j][i*i+j*j<=4])
    return dict(x=x,y=y,bg=bg,mad=mad,ann=N,lum=lum,contrast=lum-bg,ratio=(lum-bg)/max(mad,.5))
def patch(rgb,valid,x,y,r,bg,mad,latitude,scale=1.):
    j,i=np.mgrid[-15:16,-15:16]
    z=rgb[y+j,x+i,:]
    g=z.mean(axis=2)
    # Radius in display pixels. Unit directions account for unequal physical pixel sizes.
    rr=np.hypot(i,j);dx=i*np.cos(np.radians(latitude))*scale;dy=-j
    u=dx/np.maximum(np.hypot(dx,dy),.01);v=dy/np.maximum(np.hypot(dx,dy),.01)
    keep=(rr>=r[0])&(rr<=r[1])&valid[y+j,x+i]
    cover=keep.sum()/((rr>=r[0])&(rr<=r[1])).sum()
    # Missing pixels break the angular statistic. Do not estimate it for clipped rings.
    if cover<.9999 or not np.isfinite(bg):return dict(complete=False,ring=cover)
    dark=np.maximum(bg-g,0)*keep
    light=np.maximum(g-bg,0)*keep
    M=dark.sum()
    norm=max(.0001,M)
    a=(dark*u).sum()/norm;c=(dark*v).sum()/norm
    az=np.degrees(np.arctan2(a,c))%360 if M>0 else np.nan
    def means(z,ab):
        q=keep&ab
        return z[q].mean()
    lr=means(dark,i<0)-means(dark,i>0)
    # Angles from north towards east. This first moment measures brightness deficit only.
    return dict(complete=True,ring=cover,az=az,dx=a,dy=c,length=np.hypot(a,c),lr=lr,
        left=means(dark,i<0),right=means(dark,i>0),dark=dark[keep].mean(),beyond2=((g[keep]-bg)<-2*mad).mean(),
        dark_p10=np.percentile(g[keep]-bg,10),bright=light[keep].mean(),
        coreblue=np.median((z[:,:,2]-z[:,:,0])[rr<=2]),rimblue=np.median((z[:,:,2]-z[:,:,0])[keep]))
def one(n):
    row=records()[n]
    z=im(row.xref).astype('f4')
    gray=z.mean(axis=2)
    valid,blank=background(n)
    x,y,i,j=centers(n,gray,valid,blank)
    point=peak(gray,valid,x,y)
    rr=[peak(gray,blank,xx,yy) for xx,yy in zip(i,j)]
    pp=pd.DataFrame(rr)
    if not len(pp):return [],[]
    pp=pp.dropna()
    pp=pp[pp.ann>=1200]
    if not len(pp):return [],[]
    selected={'target':point}
    selected['max']=pp.loc[pp.contrast.idxmax()].to_dict()
    selected['match']=pp.loc[(pp.contrast-point['contrast']).abs().idxmin()].to_dict()
    selected['ratio']=pp.loc[(pp.ratio-point['ratio']).abs().idxmin()].to_dict()
    env=weather().loc[row.scene]
    rows=[]
    for src,info in selected.items():
        for band in [(3,10),(3,7),(5,12),(8,15)]:
            for xscale in ([1.,1./np.cos(np.deg2rad(row.y))] if band==(3,10) else [1.]):
                stats=patch(z,valid if src=='target' else blank,int(info['x']),int(info['y']),band,info['bg'],info['mad'],row.y,xscale)
                d=dict(figure=n,scene=row.scene,obj=row.object,rating=row.rating,source=src,inner=band[0],outer=band[1],
                       aspect='angular' if xscale==1 else 'square',n=len(pp),max_contrast=pp.contrast.max(),max_ratio=pp.ratio.max(),
                       **info,**stats)
                if stats.get('complete'):
                    for field in ['shadow','wind_to','stokes_to','apparent_shadow']:
                        ang=env[field]
                        d['diff_'+field]=(stats['az']-ang+180)%360-180
                rows.append(d)
    return rows,dict(figure=n,obj=row.object,scene=row.scene,n=len(pp),contrast=point['contrast'],best=pp.contrast.max(),
                     ann=point['ann'],dx=x-origin(n)[0],dy=y-origin(n)[1],stronger=(pp.contrast>point['contrast']).sum())
def run():
    out=[];ex=[]
    for n in records():
        rows,z=one(n);out+=rows
        if z:ex.append(z)
    q=pd.DataFrame(out);q.to_csv(HERE/'profiles.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    pd.DataFrame(ex).to_csv(HERE/'background.csv',index=False,float_format='%.7f')
    print(weather()[['wind_speed','wind_to','stokes_to','shadow']].round(2).to_string())
    a=q.query("inner==3 and outer==10 and aspect=='angular' and source=='target'")
    print('n',len(a),'complete',a.complete.sum(),'ann',a.ann.min(),'available',a.n.min(),a.n.max())
    print(a.query('rating==5')[['figure','contrast','max_contrast','lr','az','length','diff_shadow','diff_wind_to']].round(2).to_string(index=False))
if __name__=='__main__':run()
