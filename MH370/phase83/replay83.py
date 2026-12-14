"""Independent replay of five published parameter vectors (Zenodo 25168367).
No code or pickled objects are loaded from that archive. Order in this file is x=lon, y=lat.
"""
from pathlib import Path
import sys,io,json,hashlib
import numpy as np,pandas as pd
from scipy.interpolate import RegularGridInterpolator
from pyproj import Geod
P=Path(__file__).resolve().parent
for i in (72,8):sys.path.insert(0,str(P.parent/f'phase{i}'))
from archive72 import entry
import sat
r=np.pi/180
G=Geod(ellps='WGS84')
A=1.4*287.05287
T1=22769.416;T2=22777.443
D=T2-T1
Z=json.loads(entry(17,'unblinded_search_results.json'))['top5_unsearched_zones']
def get(k):return np.array([c[k] for c in Z])
lat,lon,heading,mach,level,rec,glide,delta=get('params').T
rank=np.arange(1,6)
with np.load(io.BytesIO(entry(17,'ncep_r2_20140307_08.npz')),allow_pickle=False) as w:
    axes=[w[k] for k in ('time_hrs_since_20140307','level_hpa','lat_deg','lon_deg')]
    wind=RegularGridInterpolator(axes,np.stack([w[k] for k in ('uwnd_ms','vwnd_ms','air_k')],axis=-1))
    assert np.all(axes[1]==[150,200,250,300,400])
def hp(fl):
    z=fl*30.48
    assert np.all(z<11000)
    return 1013.25*(1-2.25577e-5*z)**5.25588
def ncep(t,fl,xy):
    x,y=xy
    return wind(np.column_stack(np.broadcast_arrays(18+t/3600,hp(fl).clip(150,399.999999),y,x))).T
def vel(b,tas,u,v):
    a=np.array([np.sin(r*b),np.cos(r*b)])
    cross=a[1]*u-a[0]*v
    assert (tas>abs(cross)).all()
    return a*(np.sqrt(tas**2-cross**2)+u*a[0]+v*a[1])
def rates(xy,uv):
    y=xy[1]*r
    f=1-sat.E*np.sin(y)**2
    return uv/(sat.A*1.e3*r)*np.array([f**.5/np.cos(y),f**1.5/(1-sat.E)])
def cruise(t,xy):
    u,v,T=ncep(t,level,xy)
    return vel(heading,mach*np.sqrt(A*T),u,v)
def step(t,xy,dt):
    def f(tm,z):return rates(z,cruise(tm,z))
    a=f(t,xy)
    b=f(t+.5*dt,xy+.5*dt*a)
    c=f(t+.5*dt,xy+.5*dt*b)
    d=f(t+dt,xy+dt*c)
    return xy+(dt/6)*(a+2*(b+c)+d)
def otherpos(t):
    # Analytical representation and constants of physics.py, converted to km and relative seconds.
    u=18+t/3600
    d=7.292115e-5*3600*(u-19.6064549)
    l=(64.514594-.0120601159*(u-19.683)+.00443905215*np.sin(2*d))*r
    b=1.6384551*r*np.cos(d)
    return 42170.3692*(1-.000278314217*np.cos(d-2.92797489))*np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
def otherlink(t,xy,uv,fl=None):
    s=otherpos(t);v=(otherpos(t+1)-otherpos(t-1))*.5
    p,_,e,n,_=sat.frame(*xy,(level if fl is None else fl)*.03048)
    moving=(e*uv[0,:,None]+n*uv[1,:,None])*.001
    station=sat.frame(115.8852,-31.8065,.04)[0]
    ref=42164*np.array([np.cos(64.5*r),np.sin(64.5*r),0.])
    bf=157+sat.UP*(sat.dot(moving-v,sat.unit(s-p))-sat.dot(moving,sat.unit(ref-p)))
    bf+=sat.DOWN*(6425/(6425+3615.1525))*np.dot(v,sat.unit(station-s))
    bt=-495679+2e6/sat.C*(np.linalg.norm(s-p,axis=1)+np.linalg.norm(s-station))
    return bt,bf
def distance(xy,other):return G.inv(*xy,*other)[2]
def run(save=True):
    obs=pd.read_csv(P.parent/'phase8'/'observations.csv')
    b=obs[obs.seconds.isin([6062.906,9664.904,13286.905,16881.906,18898.696,22259.928,T1])]
    assert len(b)==7
    xy=np.array([lon,lat])
    t=b.seconds.iloc[0]
    tests=[];stored=[]
    for j,row in enumerate(b.itertuples()):
        goal=18898. if j==4 else row.seconds
        n=int(np.ceil((goal-t)/90))
        if n:
            h=(goal-t)/n
            for _ in range(n):
                xy=step(t,xy,h);t+=h
        t=goal
        uv=cruise(t,xy)
        bt,bf=otherlink(t,xy,uv)
        original=[111,141,168,204,217,240,182][j]
        newxy=step(t,xy,row.seconds-t)
        newuv=cruise(row.seconds,newxy)
        ob,of=otherlink(row.seconds,newxy,newuv)
        at,af=sat.link(row.seconds,*newxy,level*.03048,*newuv)
        bto0=row.bto_7820
        st=43 if j==6 else 29
        sf=7 if j==4 else 4.3
        tests.append(pd.DataFrame(dict(rank=rank,utc=row.utc,page=row.page,prior_seconds=t,seconds=row.seconds,
             lon=xy[0],lat=xy[1],e=uv[0],n=uv[1],bto=bto0,bfo_in=original,bfo=row.bfo,
             fit_t=bt,fit_f=bf,correct_time_f=of,ashton_t=at,ashton_f=af)))
        def score(a,c,fo,ts=st):
            return np.array([((a-bto0)/ts)**2 if j!=4 else 0*a,((c-fo)/sf)**2 if j!=6 else 0*c])
        stored.append(np.array([score(bt,bf,original),score(bt,bf,(252 if j==5 else original)),
                    score(ob,of,row.bfo),score(at,af,row.bfo),score(at,af,row.bfo,62 if j==6 else 29)]))
    diff=distance(xy,(get('arc7_lon'),get('arc7_lat')))
    s=np.sum(stored,axis=0)
    err=np.max(np.abs(s[0]-np.array([get('chi2_bto'),get('chi2_bfo')])),axis=0)
    result=pd.DataFrame(dict(rank=rank,arc7_error_m=diff,chi2_max_error=err,published=get('chi2_red'),
             other_bfo11=tests[5].fit_f,ashton_bfo11=tests[5].ashton_f))
    for n,values in zip(['replay','replace11','log','ashton','ashton62'],s):
        result[n]=np.sum(values,axis=0)/12
    if save:
        print(result.round(6).to_string(index=False))
        assert diff.max()<.001 and err.max()<1.e-5
        pd.concat(tests).to_csv(P/'packets.csv',index=False,float_format='%.9f')
        result.to_csv(P/'scores.csv',index=False,float_format='%.12g')
    return result
if __name__=='__main__':run()
