"""Vectorized reconstruction for constant-track search branches only. Public wind/weather arrays.
Times in seconds after 18 UTC. Airframe terms recreate an assumed model, not flight performance data.
"""
from pathlib import Path
import sys
P104=Path(__file__).resolve().parent;C104=P104/'.cache';C104.mkdir(exist_ok=True)
sys.path[:0]=[str(P104.parent/p) for p in ('phase103','phase83')]
import replay83 as ph
from grid103 import *
from scipy.ndimage import map_coordinates
w=npz(17,'ncep_r2_20140307_08')
air=np.stack([w[k] for k in ['uwnd_ms','vwnd_ms','air_k']],axis=1)
def hpa(level):
    z=30.48*level
    return np.where(z>11000,226.321*np.exp(-.000157688*(z-11000)),1013.25*(1-.0000225577*z)**5.25588)
def pressure(fl):
    return np.interp(hpa(fl).clip(150.,400.-1e-6),w['level_hpa'],np.arange(5))
def met(t,p,xy):
    if np.ndim(t):
        arg=np.array([1+t/21600,p,(xy[1]+50)*.4,(xy[0]-65)*.4])
        return np.array([map_coordinates(plane,arg,order=1,mode='nearest',prefilter=False) for plane in np.moveaxis(air,1,0)])
    a=1+t/21600
    j=int(a);tau=a-j
    g=air[j]+tau*(air[j+1]-air[j])
    u=np.array([p,(xy[1]+50)*.4,(xy[0]-65)*.4])
    return np.array([map_coordinates(f,u,order=1,mode='nearest',prefilter=False) for f in g])
def bearing(track):
    a=np.deg2rad(track)
    return np.array([np.sin(a),np.cos(a)])
def velocity(tas,b,fields):
    u,v=fields[:2]
    along=b[0]*u+b[1]*v
    return b*(along+np.sqrt(tas**2-(u*b[1]-v*b[0])**2))
def fly(t,p,xy,m,b):
    u=met(t,p,xy)
    return velocity(m*np.sqrt(ph.A*u[2]),b,u)
def head(xy,t,m,b,p,h):
    def f(dt,loc):
        return ph.rates(loc,fly(t+dt,p,loc,m,b))
    d1=f(0.,xy)
    d2=f(h*.5,xy+d1*(h*.5))
    d3=f(h*.5,xy+d2*(h*.5))
    d4=f(h,xy+d3*h)
    return xy+(d1+2*(d2+d3)+d4)*(h/6.)
def burn(mass,demand,fl,h):
    adjust=fl-350.-(200000.-mass)/625.
    return mass-(h/3600)*demand*(mass/200000.)**.85*(1.+.00018*adjust**2+.0045*np.maximum(320.-fl,0.))
def glide(xy,track,change,level,ld,recover,independent=False):
    p=pressure(level)
    t=ph.T1
    if recover:
        xy=xy+45*ph.rates(xy,fly(t,p,xy,.8,bearing(track)))
        t+=45
    b=bearing(track+change)
    span=level*30.48*ld/8
    for step in range(8):
        fl=level*(1-(step+.5)/8)
        fields=met(t,pressure(fl),xy)
        tas=123.5/np.sqrt(hpa(fl)/1013.25*288.15/fields[2])
        duration=span/tas
        xy=xy+ph.rates(xy,velocity(tas,b,fields))*duration
        t=t+(duration if independent else duration.mean())
    return xy
obs=np.array([6062.906,9664.904,13286.905,16881.906,18898.,22259.928,22769.416])
def predict(params,dt=.025,goal=240.,full=False):
    recover=params.shape[1]==8
    y,x,b,m,fl=params[:,:5].T
    xy=np.stack((x,y))
    p=pressure(fl)
    direction=bearing(b)
    mass=np.full(len(fl),198000.)
    demand=6200.*(1+1.8*(m-.82)+28*np.maximum(m-.835,0.)**2)
    t=obs[0];cost=np.zeros_like(x)
    for j,v in enumerate(obs):
        if j:
            n=int(np.ceil((v-t)/3600/dt))
            h=(v-t)/n
            for _ in range(n):
                xy=head(xy,t,m,direction,p,h)
                mass=burn(mass,demand,fl,h)
                t+=h
            t=v
        a=fly(t,p,xy,m,direction)
        bt,bf=ph.otherlink(t,xy,a,fl)
        if j!=4:
            target=[11500,11740,12780,14540,0,18040,18400][j]
            cost+=((bt-target)/(43 if j==6 else 29))**2
        if j!=6:cost+=((bf-[111,141,168,204,217,goal][j])/(7 if j==4 else 4.3))**2
        if j==5:f11=bf
    ex,ey=glide(xy,b,params[:,-1],params[:,5] if recover else fl,params[:,-2],recover)
    transit=sep(np.linalg.norm(xyz(x,y)-xyz(96.342,6.652),axis=1))
    ok=(mass>=161500.)&(mass<=173000.)&(transit<=1220.)
    if full:
        return pd.DataFrame(dict(arc7_lon=xy[0],arc7_lat=xy[1],end_lon=ex,end_lat=ey,chi2_red=cost/12,
             fuel_margin_kg=mass-165000.,ok=ok,bfo11=f11,mekar_km=transit))
    return cost,ey,ok
def test():
    inp=ph.get('params');r=predict(inp,full=True)
    for k in ['arc7_lat','arc7_lon','end_lat','end_lon','chi2_red','fuel_margin_kg']:
        print(k,abs(r[k]-ph.get(k)).max(),flush=True)
    print(r.round(5).to_string(index=False))
if __name__=='__main__':test()
