"""Measure axial orientation on the angular grid; use only statistics from the licensed scenes."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase39'))
from zoom import records,photo,lum,background,np,pd,lru_cache,cv2
G=__import__('plates').G
from profiles import peak
@lru_cache()
def wave():
    v=pd.read_csv(HERE.parent/'phase39'/'spectrum.csv')
    return v.set_index(['figure','partition'])
def axis(tensor):
    return np.angle(tensor,deg=True)/2%180
def order(e,n,w):
    z=complex(0,0)
    if (q:=float(w.sum()))>1e-10:
        e=e-(w*e).sum()/q;n=n-(w*n).sum()/q
        mass=np.sum(w*(n*n+e*e))
        if mass>0:z=np.sum(w*(n+1j*e)**2)/mass
    return axis(z),abs(z)
def scale(n):
    r=records()[n];h=.0000025
    sx=G.inv(r.x-h,r.y,r.x+h,r.y)[2];sy=G.inv(r.x,r.y-h,r.x,r.y+h)[2]
    return sx,sy
def texture(n,radius):
    # Estimate line axis perpendicular to the strongest gradient. Equal smoothing in metres.
    g=lum(photo(n));sx,sy=scale(n)
    v=cv2.GaussianBlur(g,(0,0),sigmaX=radius/sx,sigmaY=radius/sy)
    e=cv2.Sobel(v,cv2.CV_32F,1,0)/sx
    h=-cv2.Sobel(v,cv2.CV_32F,0,1)/sy
    a=background(n)[1]
    valid=cv2.erode(a.astype('u1'),np.ones((19,19),'u1'),borderType=cv2.BORDER_CONSTANT,borderValue=0)>0
    t=h[valid]+1j*e[valid]
    z=-np.sum(t*t)/np.sum(abs(t)**2)
    return axis(z),abs(z),len(t)
def field():
    rows=[]
    for n,r in records().items():
        for s in [.65,1.1,2.2]:
            az,a,k=texture(n,s)
            rows.append(dict(figure=n,scene=r.scene,obj=r.object,rating=r.rating,scale=s,axis=az,order=a,N=k))
    v=pd.DataFrame(rows)
    v.to_csv(HERE/'field.csv',index=False,float_format='%.7f')
    return v
def diff(a,b):return (a-b+90)%180-90
def measure():
    f=field();f=f[f.scale==1.1].set_index('figure')
    rows=[]
    p=pd.read_csv(HERE.parent/'phase37'/'profiles.csv.gz')
    b=p.query("inner==3 and outer==10 and aspect=='angular' and source in ['target','match','ratio']")
    ui=pd.read_csv(HERE.parent/'phase39'/'zoom.csv').set_index('figure')
    alt=pd.read_csv(HERE.parent/'phase39'/'rerender.csv')
    for v in b.itertuples():
        n=v.figure
        candidates=[(v.source,n,int(v.x),int(v.y))]
        if v.source=='target':
            for row in alt[alt.figure==n].itertuples():
                candidates.append(('repeat',row.other,int(row.x),int(row.y)))
        for source,m,x,y in candidates:
            valid=background(m)[int(source in ['match','ratio'])]
            g=lum(photo(m))
            dr=peak(g,valid,x,y) if source=='repeat' else v._asdict()
            med=dr['bg'];c=dr['contrast']
            if c<=0:continue
            j,i=np.mgrid[-15:16,-15:16];rr=np.hypot(i,j)
            a=g[y+j,x+i];ok=valid[y+j,x+i]
            sx,sy=scale(n)
            for rad in [8,12,15]:
                if not ok[rr<=rad].all():continue
                for threshold in [.1,.25,.5]:
                    w=np.maximum(a-med-threshold*c,0)*(rr<=rad)
                    ax,q=order(i*sx,-j*sy,w)
                    sq,qsq=order(i,-j,w)
                    d=dict(figure=n,scene=v.scene,obj=v.obj,rating=v.rating,source=source,view=m,square=sq,order_square=qsq,
                           radius=rad,threshold=threshold,axis=ax,order=q,weight=w.sum(),ui=bool(ui.loc[n].yellow>10),
                           sea=f.loc[n]['axis'],field_diff=diff(ax,f.loc[n]['axis']))
                    for k in range(4):
                        face=(wave().loc[(n,k),'to']+90)%180
                        d['crest%d'%k]=face;d['diff%d'%k]=diff(ax,face)
                    rows.append(d)
    a=pd.DataFrame(rows)
    a.to_csv(HERE/'axes.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    return a
def summary(a):
    rows=[]
    for keys,d in a.query("source!='repeat'").groupby(['radius','threshold','source']):
        rad,frac,src=keys
        for label,g in [('P4_5',d[(d.scene==4)&(d.rating==5)]),('P4_4',d[(d.scene==4)&(d.rating==4)]),
            ('P4_low',d[(d.scene==4)&(d.rating<4)]),('P4',d[d.scene==4]),('other',d[(d.scene<4)&~d.ui]),
            ('other5',d[(d.scene<4)&(d.rating==5)&~d.ui])]:
            if g.empty:continue
            z=np.exp(2j*np.deg2rad(g.axis))
            v=np.average(z,weights=g.order)
            u=np.exp(2j*np.deg2rad(g.sea)).mean()
            q=dict(radius=rad,threshold=frac,source=src,group=label,n=len(g),median_order=g.order.median(),
                  axis=axis(z.mean()),R=abs(z.mean()),axis_w=axis(v),R_w=abs(v),sea=axis(u),sea_R=abs(u))
            for k in ['field_diff','diff0','diff1','diff2','diff3']:
                q[k+'_ma']=abs(g[k]).mean()
                q[k+'_c']=np.cos(np.deg2rad(2*g[k])).mean()
            rows.append(q)
    b=pd.DataFrame(rows);b.to_csv(HERE/'alignment.csv',index=False,float_format='%.7f')
    print(b.query("radius==12 and threshold==.25 and source!='ratio'")[['source','group','n','median_order','axis','R','axis_w','R_w','sea','sea_R','field_diff_ma','diff0_ma','diff1_ma']].round(2).to_string(index=False))
    v=a.query("source=='target' and threshold==.25 and radius==12 and scene==4 and rating==5")
    print(v[['figure','axis','order','sea','field_diff','diff0','diff1']].round(1).to_string(index=False))
if __name__=='__main__':summary(measure())
