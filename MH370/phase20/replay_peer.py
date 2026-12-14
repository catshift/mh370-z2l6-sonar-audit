"""Independent propagation of 12 rounded parameter sets from Pinho et al. (2026).
Parameter source and attribution in REPORT.md. No external code executed.
Usage: python replay_peer.py [fetch]
"""
from pathlib import Path
import sys,io,hashlib,base64
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'phase18'))
import orbit as obs
HASH='43d57e10ff0bffea2035a4f1fc556d7072b31bcc'
BLOB='86744b6c44dd90d99b4b90a412c8d0ff2c9eb86f'
ROOT='https://raw.githubusercontent.com/rpinho/mh370-global-bto-bfo-2026/'+HASH+'/'
def grid(fetch=False):
    path=D/'.cache'/'igrf_decl_2014-03-08.npz'
    path.parent.mkdir(exist_ok=True)
    if fetch and not path.exists():
        import requests
        r=requests.get(ROOT+'data/raw/'+path.name,timeout=60)
        r.raise_for_status()
        binary=r.content
    elif path.exists(): binary=path.read_bytes()
    else: binary=base64.b64decode((path.parent/'igrf.txt').read_bytes())
    assert hashlib.sha1(b'blob '+str(len(binary)).encode()+b'\0'+binary).hexdigest()==BLOB
    if not path.exists():path.write_bytes(binary)
    with np.load(io.BytesIO(binary),allow_pickle=False) as g:
        return RegularGridInterpolator((g['lat'],g['lon']),g['D'])
def wind():
    a=[]
    for s in ['u','v']:
        txt=(D.parent/'phase2'/(s+'wnd.txt')).read_text()
        w=np.array([np.fromstring(line.split(',',1)[1],sep=',') for line in txt.splitlines() if line.startswith('[')])
        a.append(w.reshape(3,3,25,16)[:,1])
    return RegularGridInterpolator(([64800.,86400.,108000.],12.5-2.5*np.arange(25),75.+2.5*np.arange(16)),np.stack(a,axis=-1))
T0=66132.
TIMES=np.array([T0,66327.,67198.,70863.,74465.,78087.,81682.,83643.,87060.,87569.])
LIGHT=68137.18
def unit(a):
    return np.array([np.sin(np.radians(a)),np.cos(np.radians(a))])
def simulate(p,decl,w,times=TIMES,step=120.):
    h=p.feet.to_numpy()*.3048
    va=p.mach.to_numpy()*np.sqrt(1.4*287.05287*np.maximum(216.65,288.15-.0065*h))
    t1=p.t1.to_numpy()
    t2=p.t2.fillna(np.inf).to_numpy()
    a1=p.a1.to_numpy()
    a2=p.a2.fillna(0.).to_numpy()
    mag=(p['mode']=='const_mag_heading').to_numpy()
    track=(p['mode']=='const_true_track').to_numpy()
    def rate(xy,t,dt):
        x,y=xy
        u,v=uv=w((t,y,x)).T
        def follow(vec):
            tail=(vec*uv).sum(axis=0)
            return vec*(tail+np.sqrt(va**2-u*u-v*v+tail*tail))
        initial=follow(unit(np.full(len(p),300.)))
        vec=unit(a1+mag*decl((y,x)))
        first=np.where(track,follow(vec),va*vec+uv)
        f=np.clip((t+dt-t1)/dt,0.,1.)
        g=np.clip((t+dt-t2)/dt,0.,1.)
        east,north=initial*(1-f)+(f-g)*first+g*(va*unit(a2)+uv)
        e2=obs.G.es
        r=np.deg2rad(y)
        z=1-e2*np.sin(r)**2
        n=obs.G.a/np.sqrt(z)
        return np.rad2deg(np.array([east/np.cos(r),north*z/(1-e2)])/n)
    pos=np.tile([[96.5],[6.5]],(1,len(p)))
    out={times[0]:pos.copy()}
    for a,b in zip(times,times[1:]):
        n=int(np.ceil((b-a)/step))
        dt=(b-a)/n
        for i in range(n):
            t=a+i*dt
            mid=pos+.5*dt*rate(pos,t,dt)
            pos+=dt*rate(mid,t,dt)
        out[b]=pos.copy()
    return out
def line(h):
    date=obs.EPOCH[7]
    sat=min(obs.elements(),key=lambda k:abs(k[0]-obs.ordinal(date)))[1]
    v=obs.coord(date,sat)[0]
    return np.array([obs.point(obs.L0,v,z) for z in h]).T
def main():
    p=pd.read_csv(D/'pinho.csv')
    decl=grid('fetch' in sys.argv)
    w=wind()
    a=simulate(p,decl,w)
    b=simulate(p,decl,w,np.sort(np.append(TIMES,LIGHT)))
    c=simulate(p,decl,w,np.sort(np.append(TIMES,LIGHT)),10.)
    out=p.copy()
    out['end_x'],out['end_y']=a[87569.]
    out['end_error_km']=obs.geod(*a[87569.],p.lon_report.to_numpy(),p.lat_report.to_numpy())
    out['x25'],out['y25']=a[66327.]
    out['x40'],out['y40']=a[67198.]
    out['x55'],out['y55']=b[LIGHT]
    out['dt_error_km']=obs.geod(*b[LIGHT],*c[LIGHT])
    out['end_dt_error_km']=obs.geod(*a[87569.],*c[87569.])
    out['expect_x'],out['expect_y']=line(p.feet.to_numpy()*.0003048)
    out['gap_km']=obs.geod(*b[LIGHT],out.expect_x.to_numpy(),out.expect_y.to_numpy())
    out['gap_high_km']=obs.geod(*c[LIGHT],*line(p.feet.to_numpy()*.0003048+.75))
    print(out[['mode','solver','end_error_km','dt_error_km','gap_km','gap_high_km']].round(4).to_string(index=False))
    assert out.end_error_km.max()<.15
    out.to_csv(D/'peer_prediction.csv',index=False,float_format='%.8f')
if __name__=='__main__':main()
