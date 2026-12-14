"""Distinguish alignment of nominal arrivals, synthetic neighbourhoods and detector power."""
from fetch93 import *
from itertools import combinations
import numpy as np
from pyproj import Geod
R=P.parent
X=np.array([s[3] for s in ST])
Y=np.array([s[4] for s in ST])
G=Geod(ellps='WGS84')
def sphere(x,y,lon,lat):
    a=np.sin(np.radians((y-lat)*.5))**2+np.cos(np.radians(y))*np.cos(np.radians(lat))*np.sin(np.radians((x-lon)*.5))**2
    return 6371*2*np.arcsin(np.sqrt(a))
def tau(x,y):
    x=np.asarray(x)[...,None];y=np.asarray(y)[...,None]
    d=sphere(x,y,X,Y)
    return d/(1.494-.00025*(abs(y)+abs(Y))),d
def mesh():
    theta=np.repeat([41.,42.,43.],31);y=np.tile(np.arange(-40.,-24.99,.5),3)
    l,p=np.deg2rad(-1.65),np.radians(y)
    x=64.50+np.degrees(np.arccos((np.cos(np.radians(theta))-np.sin(l)*np.sin(p))/(np.cos(l)*np.cos(p))))
    return x,y,theta
def timing():
    sys.path.insert(0,str(R/'phase8'))
    import sat
    sec=22769.416
    t=sat.ephem(sec)[0]
    print('subpoint geocentric',np.degrees(np.arctan2(t[1],t[0])),np.degrees(np.arcsin(t[2]/np.linalg.norm(t))))
    y=np.linspace(-40.,-25.,1501)
    lo=np.full_like(y,75.);hi=np.full_like(y,115.)
    for _ in range(42):
        m=.5*(lo+hi)
        t=sat.link(sec,m,y,6.096,0.,0.)[0]
        lo,hi=np.where(t<18400.,m,lo),np.where(t>=18400.,m,hi)
    assert np.max(abs(t-18400.))<1.e-5
    return .5*(lo+hi),y
def endpoints():
    a=pd.read_csv(R/'phase92'/'fine.csv')[['case','lon','lat','seconds']].copy()
    a['t0']=1177.443+a.seconds
    b=pd.read_csv(R/'phase91'/'track.csv.gz').query('ref==3').iloc[-1]
    a.loc[len(a)]=[0,b.lon,b.lat,b.seconds-22777.443,b.seconds-21600]
    a['case']=a.case.astype(int)
    time,d=tau(a.lon.to_numpy(),a.lat.to_numpy())
    for j,st in enumerate(ST):
        a[st[1]+'_km']=d[:,j]
        a[st[1]]=time[:,j]+a.t0
    return a
def evaluate(x,y,group):
    a,b,c=mesh()
    tt=tau(a,b)[0]
    n=len(x)
    dt=tau(x,y)[0][:,None,:]-tt[None,:,:]
    d=sphere(x[:,None],y[:,None],a,b)
    p=np.argmin(d,axis=1)
    z=dict(group=group,x=x,y=y,theta=sphere(x,y,64.5,-1.65)*180/(6371*np.pi),
           near_km=d.min(axis=1),within_box=((abs(x[:,None]-a)<=.25)&(abs(y[:,None]-b)<=.25)).any(1))
    for k in (2,3,4):
        # Smallest continuous common-time tolerance for any k channels, then any frozen node.
        u=np.sort(dt,axis=2)
        gaps=(u[:,:,k-1:]-u[:,:,:5-k])*.5
        lo=gaps.min(axis=2)
        idx=lo.argmin(axis=1)
        j=gaps[np.arange(n),idx].argmin(axis=1)
        z[f'e{k}']=lo.min(axis=1)
        z[f'shift{k}']=u[np.arange(n),idx,j]+lo.min(axis=1)
        z[f'node{k}']=idx
        z[f'dist{k}']=d[np.arange(n),idx]
        z[f'fixed{k}']=np.sort(abs(dt),axis=2)[:,:,k-1].min(axis=1)
    z['island']=.5*np.ptp(dt[:,:,:3],axis=2).min(axis=1)
    z['same_node']=.5*np.ptp(dt[np.arange(n),p],axis=1)
    z['nearest']=p
    return pd.DataFrame(z)
def run():
    a,b,c=mesh()
    pd.DataFrame(dict(x=a,y=b,radius=c)).to_csv(P/'nodes.csv',index=False,float_format='%.10g')
    x,y=timing()
    ga=pd.read_csv(R/'phase10'/'arc_deltas.csv')
    end=endpoints()
    end.to_csv(P/'arrivals.csv',index=False,float_format='%.12g')
    print(end.iloc[-1].round(3).to_dict())
    v=[evaluate(x,y,'timing'),evaluate(ga.ga.values,-ga.s.values,'GA'),evaluate(end.lon.values,end.lat.values,'end')]
    v[-1]['case']=end['case']
    z=pd.concat(v,ignore_index=True)
    z.to_csv(P/'actual.csv.gz',index=False,float_format='%.12g',compression=dict(method='gzip',mtime=0))
    rng=np.random.default_rng(930370)
    parts=[]
    for k in range(10):
        i=np.repeat(np.arange(len(a)),40)
        r=evaluate(a[i]+rng.uniform(-.25,.25,len(i)),b[i]+rng.uniform(-.25,.25,len(i)),'synthetic_box')
        parts.append(r)
    ref=pd.concat(parts,ignore_index=True)
    z=pd.concat([z,ref])
    print(z.groupby('group')[['theta','near_km','within_box','e2','e3','e4','island','fixed3','fixed4']].median().round(2))
    rows=[]
    for tag,m in z.groupby('group'):
        for name in ['theta','near_km','within_box','e2','e3','e4','island','fixed2','fixed3','fixed4','same_node','dist3','shift3']:
            q=m[name].astype(float)
            rows.append(dict(group=tag,metric=name,n=len(q),mean=q.mean(),low=q.min(),p05=q.quantile(.05),med=q.median(),p95=q.quantile(.95),high=q.max(),
                within3=(q<=3).sum(),within6=(q<=6).sum(),within12=(q<=12).sum(),within20=(q<=20).sum()))
    s=pd.DataFrame(rows)
    s.to_csv(P/'mismatch.csv',index=False,float_format='%.10g')
    print(s[s.metric.isin(['e3','e4','within_box','island'])].round(3).to_string(index=False))
    print(v[-1].round(3).iloc[-1].to_dict())
if __name__=='__main__':run()
