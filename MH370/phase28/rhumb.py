"""Conditional rhumb intersections. Geometry independent of the flight integrator.
For geometric heights only, query the same ERA5 pressure-level surface.
"""
from pathlib import Path
import sys
WORK=Path(__file__).resolve().parent
sys.path.insert(0,str(WORK.parent/'phase27'))
from trace import *
from itertools import product
from functools import lru_cache
from scipy.optimize import brentq
def save(df,f,fmt='%.11g'):
    write(df,str(WORK/f),fmt)
def psi(y):
    s=np.sin(y*RAD);e=G.es**.5
    return np.arctanh(s)-e*np.arctanh(e*s)
def point(x0,y0,az,y):
    # Isometric latitude on the reference ellipsoid, not on the pressure surface.
    x=x0+np.tan(RAD*az)*(psi(y)-psi(y0))/RAD
    return x
def distance(y0,y,az,h):
    d=G.inv(*np.broadcast_arrays(90.,y0,90.,y))[2]
    return (d+1000.*h*abs(y-y0)*RAD)/np.abs(np.cos(az*RAD))
def anchors():
    other=pd.read_csv(WORK.parent/'phase18'/'regional.csv').query('threshold==.4 and component==126').iloc[0]
    return dict(sheet=orb.L0,peak=(94.12917717,5.368743895),south=(float(other.x),float(other.y)))
@lru_cache(None)
def starting(label,fl):
    q=anchors()[label]
    t=U+op.scan(*q)
    return t,*airborne(q,fl,t)
def table():
    cfg=pd.DataFrame([(a,fl,ang,i,*starting(a,fl)) for a,fl,ang,i in
        product(anchors(),[300,320,350,370,380,390,400],np.arange(180.,190.0001,.25),[0,1,2,3,5,6])],
        columns='source fl angle j epoch x0 y0'.split())
    lvl=cfg.fl.to_numpy()
    t0,x0,y0,az=[cfg[k].to_numpy() for k in ['epoch','x0','y0','angle']]
    j=cfg.j.to_numpy()
    n0=len(cfg)
    t=n.TS[j]
    ah=np.where(j==6,6.096,-1.)
    outer=[]
    for k in range(0,n0,360):
        ii=np.arange(k,min(k+360,n0))
        yy=np.linspace(y0[ii],-46.,512,axis=1)
        idx=np.broadcast_to(ii[:,None],yy.shape)
        def evaluate(i,y,det=False):
            x=point(x0[i],y0[i],az[i],y)
            z=at(t[i],x,y,lvl[i])
            h=np.where(ah[i]>0,ah[i],z[:,9].reshape(x.shape))
            dt=n.link(t[i],x,y,h,0.,0.)[0]-n.BT[j[i]]
            if not det:return dt
            return x,h,dt
        res=evaluate(idx,yy)
        lo=res.min(1)
        kmin=res.argmin(1)
        cfg.loc[ii,'min_us']=lo
        cfg.loc[ii,'lat_min']=yy[np.arange(len(ii)),kmin]
        u,v=np.where(np.signbit(res[:,:-1])!=np.signbit(res[:,1:]))
        i=ii[u];a=yy[u,v];b=yy[u,v+1];sa=res[u,v]>0
        if not len(i):continue
        for _ in range(27):
            w=(a+b)*.5
            sel=sa==(evaluate(i,w)>0)
            a=np.where(sel,w,a);b=np.where(sel,b,w)
        y=(a+b)*.5
        x,h,err=evaluate(i,y,True)
        assert max(abs(err))<1e-5
        ht=at(t0[i],x0[i],y0[i],lvl[i])[:,9]
        height=at(t[i],x,y,lvl[i])[:,9]
        d=distance(y0[i],y,az[i],(height+ht)/2)
        d1=distance(y0[i],y-.01,az[i],(height+ht)/2)
        slope=(evaluate(i,y-.01)-err)*1000./(d1-d)
        outer.append(pd.DataFrame(dict(key=i,lon=x,lat=y,h=h,km=d*.001,slope_us_km=slope,
                   avg_kt=d/(t[i]-t0[i])/K,us=err,sigma_km=np.where(j[i]==6,62.,29.)/abs(slope))))
    df=cfg.merge(pd.concat(outer),how='left',left_index=True,right_on='key')
    df['event']=np.array(n.EVENTS)[df.j]
    df['branch']=np.where(df.lat.isna(),'none',np.where(df.slope_us_km>0,'out','in'))
    df=df.sort_values(['source','fl','angle','j','branch'])
    save(df,'rhumb.csv.gz')
    q=df.query("source=='sheet' and fl==380 and angle==186")
    print(q[['event','branch','lon','lat','min_us','km','avg_kt','slope_us_km','sigma_km']].round(4).to_string(index=False))
    group=['source','fl','angle']
    # Each event can have two roots. Use the one nearest the 470 kt reference only for a diagnostic.
    q=df.assign(pull=abs(df.avg_kt-470.)).sort_values('pull').groupby(group+['event'],dropna=False).head(1)
    q=q.sort_values(group+['j'])
    q['elapsed']=n.TS[q.j.to_numpy()]-q.epoch
    q['seg_kt']=q.groupby(group).km.diff()*1000/K/q.groupby(group).elapsed.diff()
    q.loc[q.j==0,'seg_kt']=q.loc[q.j==0,'avg_kt']
    save(q,'intervals.csv.gz')
    print(q.query("source=='sheet' and fl==380 and angle in [184,185,185.5,186,186.5,187,188]").pivot(index='angle',columns='j',values='seg_kt').round(2))
if __name__=='__main__':table()
