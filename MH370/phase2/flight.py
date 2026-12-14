"""Conditional MH370 profiles. All times UTC, SI except as noted."""
from pathlib import Path
import numpy as np, json,os
from scipy.ndimage import map_coordinates
from scipy.interpolate import CubicHermiteSpline
import pandas as pd
from pyproj import Geod
os.chdir(Path(__file__).resolve().parent)
geod=Geod(ellps='WGS84')
def read(v):
 lines=Path(v+'.txt').read_text().splitlines()
 return np.array([[float(s) for s in l.split(',')[1:]] for l in lines if l.startswith('[')]).reshape(3,3,25,16)
fields=[read(v) for v in ['uwnd','vwnd','air']]
assert all(np.isfinite(a).all() for a in fields)
J=json.load(open('flight-paths-inputs.json',encoding='utf8'))
def sec(t):return np.dot([3600,60,1],list(map(int,t.split(':'))))-18*3600
sat=np.array([[sec(row[0]),*row[1:]] for row in J['satellite_table4']['rows']])
spline=CubicHermiteSpline(sat[:,0],sat[:,1:4],sat[:,4:7])
t=np.array([sec(s) for s in ['19:41:03','20:41:05','21:41:27','22:41:22','23:14:03','24:11:00','24:19:29']])
S=spline(t);V=spline(t,1)
G=np.array([-2368.8,4881.1,-3342.0])
ref=np.array([11500,11740,12780,14540,0,18040,18400])
freq=np.array([111,141,168,204,217,252,182])
sat_corr=np.array([-1,-1,-18,-29,-33,-38,-38])
def norm(x):return np.linalg.norm(x,axis=-1)
def unit(x):return x/norm(x)[...,None]
def dot(x,y):return np.sum(x*y,axis=-1)
r=np.pi/180; a=6378.137;e2=.00669437999014
def xyz(lat,lon,h):
 N=a/np.sqrt(1-e2*np.sin(lat*r)**2)
 u=(N+h)*np.cos(lat*r)
 return np.stack([u*np.cos(lon*r),u*np.sin(lon*r),(N*(1-e2)+h)*np.sin(lat*r)],axis=-1)
nom=xyz(0,64.5,36210.12)
def predict(lat,lon,h,u,v):
 P=xyz(lat,lon,h); C=xyz(lat,lon,0)
 bto=2e6/299792.458*(norm(P-S)+norm(S-G))-495679
 x=lon*r;y=lat*r
 w=np.stack([-u*np.sin(x)-v*np.cos(x)*np.sin(y),u*np.cos(x)-v*np.sin(x)*np.sin(y),v*np.cos(y)],axis=-1)/1000
 up=1646.6525e6/299792.458
 bfo=150+sat_corr+up*(dot(w-V,unit(S-P))-dot(w,unit(nom-C)))+3615.1525e6/299792.458*dot(V,unit(G-S))
 return bto,bfo
def validation():
 j=np.array([z[1:] for z in J['jon_table9_check']['rows'][-7:]])
 theta=j[:,2]*r
 bf=predict(j[:,0],j[:,1],10.668,j[:,3]*np.sin(theta)/3.6,j[:,3]*np.cos(theta)/3.6)[1]
 print('Published example vs reconstruction',np.round(np.c_[j[:,-2],bf,bf-j[:,-2]],3))
 assert np.max(abs(bf-j[:,-2]))<2
def met(T,Y,X,fl):
 z={350:1.232,400:2,300:.0}[fl] # pressure near 238.4, 187.5 (200 proxy), 301 hPa
 pos=[np.full_like(Y,T/21600),np.full_like(Y,z),(12.5-Y)/2.5,(X-75)/2.5]
 return [map_coordinates(q,pos,order=1,mode='nearest') for q in fields]
def run(yend,p,mode='track',fl=350,ratio=1,last=20000,step=360):
 x=p[:,0];y=yend; mach=p[:,1]/1000; res=[]
 def rate(T,y,x,index):
  U,W,K=met(T,y,x,fl)
  if mode=='calm': U=U*0;W=W*0
  theta=(p[:,2]+(p[:,3] if mode=='turn' and index<2 else 0))*r
  st=np.sin(theta);ct=np.cos(theta)
  speed=mach*np.sqrt(1.4*287.05*K)*(ratio if index==5 else 1)
  if mode=='heading':u=speed*st+U;v=speed*ct+W
  else:
   gs=U*st+W*ct+np.sqrt(speed**2-(U*ct-W*st)**2)
   u=gs*st;v=gs*ct
  k=1-e2*np.sin(y*r)**2
  return v/(a*1e3*(1-e2)*k**-1.5*r),u/(a*1e3*k**-.5*np.cos(y*r)*r),u,v,U,W,K
 for i in range(6,-1,-1):
  res.append([y,x,*rate(t[i],y,x,min(i,4))[2:]])
  if i==0:break
  n=int(np.ceil((t[i]-t[i-1])/step));d=(t[i-1]-t[i])/n
  for j in range(n):
   T=t[i]+j*d
   dy,dx=rate(T,y,x,i-1)[:2]
   dy,dx=rate(T+d/2,y+dy*d/2,x+dx*d/2,i-1)[:2]
   y=y+dy*d;x=x+dx*d
 Y,X,u,v,wind_e,wind_n,temp=np.array(res[::-1]).transpose(1,2,0)
 h=np.array([fl*100]*6+[last])*.0003048
 bt,bf=predict(Y,X,h,u,v)
 return bt,bf,Y,X,wind_e,wind_n,temp
def solve(mode='track',fl=350,ratio=1,last=20000,shift=0,bias=0,step=360, fuel=False):
 # Array of independent latitudes, plus three initial guesses.
 lats=np.arange(-26.,-40.01,-.25)
 Y=np.tile(lats,3); num=len(Y)
 p=np.stack([np.interp(-Y,[26,30,33,35,37,39,40],[101.3,98.3,95.25,92.85,89.96,86.38,84.3]),np.repeat([780.,810.,835.],len(lats)),180+2*(-Y-34)],axis=1)
 lo=[81,740,145];hi=[106,850,215]
 if mode=='turn':
  p=np.c_[p,np.repeat([-5.,0.,5.],len(lats))];lo+=[-12];hi+=[12]
 def calc(y,p,details=False):
  bt,bf,Y0,X0,U,W,K=run(y,p,mode,fl,ratio,last,step)
  db=(bt-ref)[:,[0,1,2,3,5,6]];db[:,-1]-=shift
  df=bf+bias-freq
  # 23:14 frequency is completely withheld. No constant altitude fit to 00:19 BFO.
  R=np.c_[db/[29]*np.array([1,1,1,1,1,29/62]),df[:,[0,1,2,3,5]]/7]
  knots,times=([400,443,466,475,500],[6.6,6.2,5.9,5.6,4.7]) if fl==350 else ([417,469,475,494],[6.1,6.,5.9,5.])
  isa=218.81 if fl==350 else 216.65
  sp=p[:,1]/1000*np.sqrt(1.4*287.05*isa)*3600/1852
  margin=60*np.interp(sp,knots,times)-(sec("24:17:30")-sec("18:28:06"))/60
  if fuel:R=np.c_[R,margin/12]
  if not details:return R
  D=geod.inv(np.full(len(y),95.8),np.full(len(y),6.9),X0[:,0],Y0[:,0])[2]/(t[0]-sec("18:25:27"))*3600/1852
  out=dict(lat=y,lon=p[:,0],mach=p[:,1]/1000,angle=p[:,2],early_delta=p[:,3] if mode=='turn' else 0,lat1941=Y0[:,0],lon1941=X0[:,0],min_gs_from_example_kt=D,score=(R**2).sum(1),bto_rms=np.mean(db**2,1)**.5,bfo_rms=np.mean(df[:,[0,1,2,3,5]]**2,1)**.5,holdout2314_hz=df[:,4],expected_level0019_hz=bf[:,-1]+bias,isa_margin_min=margin,actual_mean_sample_K=K.mean(1))
  for i,label in enumerate(('1941','2041','2141','2241','2314','0011','0019')):
   for key,M in [('y',Y0),('x',X0),('east_ms',U),('north_ms',W),('kelvin',K),('bfo_hz',bf),('bto_us',bt)]:
    out[key+label]=M[:,i]+(bias if key=='bfo_hz' else 0)
  return pd.DataFrame(out)
 # Damped vectorized Gauss-Newton with per-track trust adjustment.
 size=p.shape[1]; inc=np.array([.00015,.03,.002,.002][:size]); damp=np.full(num,.001)
 for i in range(13):
  q=np.concatenate([p]+[p+d for d in np.diag(inc)])
  M=calc(np.tile(Y,size+1),q).reshape(size+1,num,-1)
  residual=M[0];J=(M[1:]-M[0]).transpose(1,2,0)/inc
  H=J.transpose(0,2,1)@J
  delta=np.linalg.solve(H+np.eye(size)*damp[:,None,None]*(H+1e-6),J.transpose(0,2,1)@residual[:,:,None])[:,:,0]
  new=np.clip(p-delta,lo,hi)
  better=(calc(Y,new)**2).sum(1)<(residual**2).sum(1)
  p[better]=new[better];damp=np.clip(damp*np.where(better,.35,8),1e-7,1e4)
 data=calc(Y,p,True).sort_values('score').drop_duplicates('lat').reset_index(drop=True)
 return data
if __name__=='__main__':
 validation()
 cases={'base':{},'delay40':{'shift':40},'slow':{'ratio':.90},'high':{'last':35000},'low':{'last':5000},'bias-4':{'bias':-4},'bias+4':{'bias':4},'heading':{'mode':'heading'},'turn':{'mode':'turn'},'calm':{'mode':'calm'},'FL400':{'fl':400},'fine':{'step':120},'fuel12':{'fuel':True},'turnFuel':{'mode':'turn','fuel':True}}
 allrows=[]
 for name,cfg in cases.items():
  data=solve(**cfg);data['case']=name;allrows.append(data)
  print(name,np.round(data.iloc[0,:14].astype(float).values,3),flush=True)
 pd.concat(allrows).to_csv('profiles.csv',index=False,float_format='%.6f')
