"""Independent ECEF link model. UTC seconds from 07 Mar 18:00, degrees, km, surface m/s.
The speed and vertical velocity are Earth-relative. The nominal compensation ignores height.
"""
from signals import ROOT,EPOCH,np,pd,json
from scipy.interpolate import CubicHermiteSpline
J=json.loads((ROOT.parent/'phase2/flight-paths-inputs.json').read_text(encoding='utf8'))
def sec(t):return np.dot([3600,60,1],np.array(t.split(':'),float))-18*3600
def utc(t):return (EPOCH+pd.Timedelta(seconds=float(t))).strftime('%H:%M:%S.%f')[:-3]
sat4=np.array([[sec(t),*r] for t,*r in J['satellite_table4']['rows']])
afc=np.array([[sec(t),z] for t,z in J['sat_afc_hz']['rows']])
spline=CubicHermiteSpline(sat4[:,0],sat4[:,1:4],sat4[:,4:])
GES=np.array([-2368.8,4881.1,-3342.])
C=299792.458
UP=1646.6525e6/C
DOWN=3615.1525e6/C
R=np.pi/180
A=6378.137
E=.0066943799901413165
def unit(a):return a/np.linalg.norm(a,axis=-1)[...,None]
def dot(a,b):return np.sum(a*b,axis=-1)
def frame(x,y,h=0.):
    l,b=x*R,y*R
    s,c=np.sin(l),np.cos(l)
    z,w=np.sin(b),np.cos(b)
    N=A/np.sqrt(1-E*z*z)
    east=np.stack([-s,c,s*0],axis=-1)
    north=np.stack([-z*c,-z*s,w],axis=-1)
    up=np.stack([w*c,w*s,z],axis=-1)
    base=np.stack([N*w*c,N*w*s,N*(1-E)*z],axis=-1)
    return base+up*h[...,None] if isinstance(h,np.ndarray) else base+up*h,base,east,north,up
NOM=frame(64.5,0.,36210.12)[0]
def ephem(t):
    t=np.asarray(t)
    if np.any(t<sat4[0,0]) or np.any(t>sat4[-1,0]):raise ValueError('No extrapolation of satellite state')
    return spline(t),spline(t,1),np.interp(t,afc[:,0],afc[:,1])
def link(t,x,y,h,u,v,vz=0.,bias=150.,state=None,details=False,nom=NOM):
    S,V,O=ephem(t) if state is None else state
    x,y,h,u,v,vz=np.broadcast_arrays(x,y,h,u,v,vz)
    P,base,e,n,z=frame(x,y,h)
    g=GES-S
    s=S-P
    bto=2.e6/C*(np.linalg.norm(s,axis=-1)+np.linalg.norm(g,axis=-1))-495679
    wh=(e*u[...,None]+n*v[...,None])*.001
    sat_dir=unit(s)
    air=UP*dot(wh+z*vz[...,None]*.001,sat_dir)
    usat=-UP*dot(V,sat_dir)
    down=DOWN*dot(V,unit(g))
    comp=-UP*dot(wh,unit(nom-base))
    bfo=air+usat+down+comp+O+bias
    if details:return bto,bfo,air,usat,down,comp,O,UP*dot(sat_dir,z)*.001
    return bto,bfo
def validate():
    j=J['jon_table9_check']['rows']
    t=np.array([sec(a[0]) for a in j])
    y,x,track,sp,da,ds,dd,dc,o,b,target,data=np.array([row[1:] for row in j]).T
    h=np.where(sp>0,10.668,0.)
    bt,bf,air,usat,down,comp,off,d=link(t,x,y,h,sp/3.6*np.sin(track*R),sp/3.6*np.cos(track*R),details=True)
    q=pd.DataFrame(dict(time=[a[0] for a in j],km=h,bfo=bf,published=target,delta=bf-target,
        d_air=air-da,d_sat=usat-ds,d_down=down-dd,d_comp=comp-dc,d_afc=off-o,bto=bt,hz_per_1000fpm=d*5.08))
    assert np.max(abs(bf-target))<2.
    assert np.max(abs(down-dd))<1.
    assert np.max(abs(off-o))==0.
    q.to_csv(ROOT/'check_ashton.csv',float_format='%.6f',index=False)
    return q
if __name__=='__main__':
    print(validate().round(3).to_string(index=False))
