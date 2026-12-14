"""Short-horizon predictions from the 2014 BW return sequence. Credit: SOURCES.md."""
from outbound import *
from itertools import product
import sys
from pyproj import CRS
from scipy.optimize import least_squares
sys.path.insert(0,str(ROOT.parent))
from ga_public import features
REF_TIME=64800+110.257
def refs():
    a=next(p for p in features('RADAR_Polylines',True) if p['attributes']['OID']==1)
    b=a['geometry']['paths'][0]
    return tuple(b[0][:2]),tuple(b[1][:2])
REF,END=refs()
LOCAL=CRS.from_proj4(f'+proj=aeqd +lat_0={REF[1]} +lon_0={REF[0]} +ellps=WGS84 +units=m')
xy=Transformer.from_crs(4326,LOCAL,always_xy=True).transform
ll=Transformer.from_crs(LOCAL,4326,always_xy=True).transform
WINDOWS=[45,60,90,120,180,240]
A=reports('BW_PSR_MH370')
T=A.ToD.to_numpy()
def frame(lon,lat):return np.column_stack(xy(lon,lat))/1852.
def unpack(p):return ll(p[...,0]*1852.,p[...,1]*1852.)
def loc(tag,ft=30000.,dr=0.,da=0.):
    if tag=='csv':x,y=A.lon.values,A.lat.values
    elif tag=='csvC':x,y=A.lonC.values,A.latC.values
    elif tag=='xy':x,y=A.lon2.values,A.lat2.values
    else:
        theta=A.thetaC.values if tag=='corr' else A.theta.values-(.6 if tag=='minus06' else 0.)
        x,y=ground('BW',theta+da,A.rho.values+dr,ft)
    p=frame(x,y)
    assert np.isfinite(p).all()
    return p
def model(t,p,target,kind='ols'):
    x=(t-target)/3600.
    H=np.column_stack([np.ones(len(t)),x])
    coef=np.linalg.lstsq(H,p,rcond=None)[0]
    if kind=='robust':
        w=np.ones(len(t))
        for j in range(10):
            q=w[:,None]**.5
            coef=np.linalg.lstsq(H*q,p*q,rcond=None)[0]
            r=np.linalg.norm(p-H@coef,axis=1)
            w=np.minimum(1.,.2/np.maximum(r,.001))
    if kind=='pairs':
        j,k=np.where(t[None,:]-t[:,None]>=min(25.,(t[-1]-t[0])/2))
        v=np.median((p[k]-p[j])/(x[k]-x[j])[:,None],axis=0)
        coef=np.array([np.median(p-x[:,None]*v,axis=0),v])
    if kind=='time':
        u=np.diff(np.r_[t[0],(t[:-1]+t[1:])/2.,t[-1]])
        q=np.sqrt(u[:,None])
        coef=np.linalg.lstsq(H*q,p*q,rcond=None)[0]
    residual=p-H@coef
    return coef[0],coef[1],residual
def scores(P,V):
    x,y=unpack(P)
    speed=np.hypot(V[...,0],V[...,1])
    angle=(np.degrees(np.arctan2(V[...,0],V[...,1])))%360.
    return x,y,speed,angle
def stats(t,p,at,kind='ols'):
    P,V,r=model(t,p,at,kind)
    x,y,s,b=scores(P,V)
    return dict(n=len(t),span=t[-1]-t[0],x=x,y=y,kt=s,b=b,E=P[0],N=P[1],dist=np.linalg.norm(P),
                east=V[0],north=V[1],rms=np.mean((r*r).sum(1))**.5,high=np.linalg.norm(r,axis=1).max())
def cases():
    for name in ['csv','csvC','xy']:yield name,None,0.,0.
    for name,h in product(['raw','corr','minus06'],[0.,10000.,20000.,25000.,30000.,35000.,40000.]):
        yield name,h,0.,0.
    for h,dr,da in product([20000.,30000.,40000.],[-.25,-.17,0.,.25],[-.25,0.,.2,.25]):
        if dr!=0 or da!=0:yield 'corr',h,dr,da
def compare():
    out=[]
    for tag,h,dr,da in cases():
        p=loc(tag,h,dr,da)
        for w,kind in product(WINDOWS,['ols','robust','pairs','time']):
            us=T>=T[-1]-w
            assert us.sum()>=4
            a=stats(T[us],p[us],REF_TIME,kind)
            dt=(T[-1]-REF_TIME)/3600.
            a['atX'],a['atY']=ll((a['E']+a['east']*dt)*1852.,(a['N']+a['north']*dt)*1852.)
            a['to_end'],_,d=G.inv(a['x'],a['y'],*END)
            a['to_end']%=360.
            a['required']=d/1852.*3600./(64800+1332.207-REF_TIME)
            x,y,_=G.fwd(a['x'],a['y'],a['b'],a['kt']*1852.*(64800+1332.207-REF_TIME)/3600.)
            a['miss_end']=G.inv(x,y,*END)[2]/1852.
            out.append(dict(name=tag,ft=h,dr=dr,da=da,w=w,method=kind,**a))
    q=pd.DataFrame(out)
    save(q,'endpoint')
    s=q.query("w==180 and dr==0 and da==0 and (ft==30000 or ft!=ft) and method=='ols'")
    print(s[['name','n','x','y','kt','b','dist','rms','to_end','required','miss_end']].round(4).to_string(index=False))
    d=q.query("ft==30000 and dr==0 and da==0 and name=='corr' and method=='ols'")
    print(d[['w','n','x','y','kt','b','dist','rms']].round(4).to_string(index=False))
def forecast():
    out=[]
    for tag in ['raw','corr','csv','csvC','minus06']:
        p=loc(tag)
        for j,tm in enumerate(T):
            for lag,w in product([30,60],WINDOWS):
                m=(T<=tm-lag)&(T>=tm-lag-w)
                if m.sum()<4 or np.ptp(T[m])<20:continue
                actual=tm-T[m][-1]
                for kind in ['ols','robust']:
                    a=stats(T[m],p[m],tm,kind)
                    r=np.hypot(p[j,0]-a['E'],p[j,1]-a['N'])
                    out.append(dict(name=tag,i=j,seg='west' if j>=73 else 'earlier',lag=lag,w=w,method=kind,
                        actual=actual,n=a['n'],start=T[m][0],span=a['span'],kt=a['kt'],b=a['b'],rms=a['rms'],error=r))
    q=pd.DataFrame(out)
    q.to_csv(ROOT/'short_forecasts.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    z=[]
    for name,t in [('all',q),('within10',q[q.actual<=q.lag+10]),('west_only',q[(q.actual<=q.lag+10)&(q.start>=T[73])])]:
        b=t.groupby(['name','seg','lag','method','w']).agg(n=('error','size'),median=('error','median'),mean=('error','mean'),
                 p90=('error',lambda w:w.quantile(.9)),worst=('error','max'),lag_med=('actual','median')).reset_index()
        b['filter']=name;z.append(b)
    a=pd.concat(z,ignore_index=True)
    save(a,'forecast_summary')
    print(a.query("name=='corr' and method=='ols' and seg=='west' and w==180").round(3).to_string(index=False))
def uncertainty(n=10000):
    rng=np.random.default_rng(64370)
    out=[]
    for tag,w in product(['csvC','corr','raw','minus06'],[90,180,240]):
        tt=T[T>=T[-1]-w];P=loc(tag)[-len(tt):]
        H=np.column_stack([np.ones(len(tt)),(tt-REF_TIME)/3600.])
        A=np.linalg.pinv(H)
        q=H@(A@P)
        err=(P-q)*np.sqrt(len(tt)/(len(tt)-2))
        for m in [1,3,5]:
            blocks=rng.integers(0,len(tt),size=(n,1+len(tt)//m))
            ix=((blocks[:,:,None]+np.arange(m))%len(tt)).reshape(n,-1)[:,:len(tt)]
            u=A@(q+err[ix])
            x,y,s,b=scores(u[:,0],u[:,1])
            for label,v in [('east_nm',u[:,0,0]),('north_nm',u[:,0,1]),('speed',s),('bearing',b)]:
                a,c,d=np.quantile(v,[.025,.5,.975])
                out.append(dict(name=tag,w=w,block=m,variable=label,n=n,p025=a,p50=c,p975=d,std=v.std()))
    save(pd.DataFrame(out),'endpoint_boot')
if __name__=='__main__':compare();forecast();uncertainty()
