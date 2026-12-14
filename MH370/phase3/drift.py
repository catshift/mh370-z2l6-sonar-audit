from pathlib import Path
import numpy as np, pandas as pd, os
from scipy.ndimage import map_coordinates
from arcsource import arc
os.chdir(Path(__file__).resolve().parent)
angles={'current':(0,0),'wind1':(.01,0),'wind1L':(.01,20),'wind2L':(.02,20),'wind3L':(.03,20),'wind2R':(.02,-20)}
lats=[26.,28.,30.,32.,34.25,35.,36.,37.5,38.25,39.5]
def hav(x,y,X,Y):
 r=np.pi/180
 return 12742*np.arcsin(np.sqrt(np.sin((y-Y)*r/2)**2+np.cos(y*r)*np.cos(Y*r)*np.sin((x-X)*r/2)**2))
def setup():
 global t,y,x,v,tw,yw,xw,w,land
 fields=np.load('fields.npz')
 t,y,x,v,tw,yw,xw,w,land=[fields[i] for i in ['t','y','x','v','tw','yw','xw','w','land']]
def coords(X,Y):
 return (Y-y[0])/.5,(X-x[0])/.5
def valid(X,Y):
 return (X>x[0])&(X<x[-1])&(Y>y[0])&(Y<y[-1])&(~map_coordinates(land,coords(X,Y),order=0,mode='nearest'))
def rate(X,Y,T,e,n):
 time=np.interp(T,t,np.arange(len(t)))
 ij=[np.broadcast_to(time,X.shape),*coords(X,Y)]
 wij=[np.broadcast_to(T*4,X.shape),np.interp(-Y,-yw,np.arange(len(yw))),(X-xw[0])/1.875]
 u,b=[map_coordinates(a,ij,order=1,mode='nearest') for a in v]
 U,B=[map_coordinates(a,wij,order=1,mode='nearest') for a in w]
 return u+U*e-B*n,b+B*e+U*n
def move(X,Y,T,e,n,dt):
 k=dt*86400/111195
 u,b=rate(X,Y,T,e,n)
 ym=Y+b*k/2;xm=X+u*k/2/np.cos(np.deg2rad(Y))
 u,b=rate(xm,ym,T+dt/2,e,n)
 return X+u*k/np.cos(np.deg2rad(ym)),Y+b*k
def buoy_sample():
 # First continuous track of each available type per drifter, with no drogue-state changes.
 a=np.load('buoys.npz')['obs']; a[:,1]=(a[:,1]-1394236800)/86400;a[:,4]=(a[:,4]-1394236800)/86400
 result=[]
 for j in np.unique(a[:,0]):
  p=a[a[:,0]==j];d,X,Y,loss=p[:,1:].T
  for dur in [30,90,180]:
   N=4*dur
   if len(d)<=N:continue
   interior=(X>49)&(X<108)&(Y>-42)&(Y<-14)
   ok=interior[:-N]&(d[N:]-d[:-N]==dur)
   for kind,criterion in [('free',d[:-N]>loss[:-N]+1),('drogue',d[N:]<loss[N:]-1)]:
    where=np.flatnonzero(ok&criterion)
    if not len(where):continue
    i=where[0];result.append([int(j),d[i],X[i],Y[i],kind,dur,X[i+N],Y[i+N]])
 return pd.DataFrame(result,columns=['id','start_day','lon','lat','type','days','end_lon','end_lat'])
def validate():
 df=buoy_sample();curve=[]
 for dur,q in df.groupby('days'):
  q=q.copy();x0=q.lon.to_numpy();y0=q.lat.to_numpy();T=q.start_day.to_numpy()
  q['static']=hav(x0,y0,q.end_lon,q.end_lat)
  for s in [0,.005,.01,.015,.02]:
   X=x0.copy();Y=y0.copy();active=valid(X,Y)
   for j in range(2*dur):
    co=move(X,Y,T+j*.5,s,0,.5)
    X,Y=co;active&=valid(X,Y)
   q[f'w{s}']=np.where(active,hav(X,Y,q.end_lon,q.end_lat),np.nan)
  curve.append(q)
 r=pd.concat(curve);r.to_csv('buoy_test.csv',index=False)
 full=r.dropna();print('validation counts, total and complete',r.groupby(['type','days']).size(),full.groupby(['type','days']).size())
 print(full.groupby(['type','days'])[['static','w0','w0.005','w0.01','w0.015','w0.02']].median().round())
def simulate(name,N,K,dt,seed):
 rng=np.random.default_rng(seed)
 a=pd.DataFrame([(y0,k,*params) for y0 in lats for k,params in angles.items()],columns=['south','case','coefficient','angle'])
 df=a.loc[a.index.repeat(N)].reset_index(drop=True)
 X=np.array([arc(-z,20000) for z in lats]).repeat(len(angles)*N)
 Y=-df.south.to_numpy()
 Y=Y+rng.normal(0,10/111.195,len(Y))
 X=X+rng.normal(0,10/111.195,len(X))/np.cos(np.deg2rad(Y))
 e=df.coefficient.values*np.cos(np.deg2rad(df.angle.values));n=df.coefficient.values*np.sin(np.deg2rad(df.angle.values))
 close=np.full(len(X),np.inf);recent=close.copy();first=close.copy()
 end=np.full(len(X),508.);sigma=np.sqrt(2*K*dt*86400)/111195
 alive=valid(X,Y);assert alive.all()
 for j in range(int(508/dt)):
  T=(j+1)*dt;i=np.flatnonzero(alive)
  xx,yy=move(X[i],Y[i],T-dt,e[i],n[i],dt)
  yy+=rng.normal(0,sigma,len(i));xx+=rng.normal(0,sigma,len(i))/np.cos(np.deg2rad(yy))
  X[i]=xx;Y[i]=yy
  dist=hav(xx,yy,55.5,-21.1)
  close[i]=np.minimum(close[i],dist)
  if T>=418:recent[i]=np.minimum(recent[i],dist)
  hit=i[dist<=150];first[hit]=np.minimum(first[hit],T)
  leave=i[~valid(xx,yy)];alive[leave]=False;end[leave]=T
  if j%240==0:print(name,T,len(i),flush=True)
 df['min_km']=close;df['recent_km']=recent;df['first150']=first;df['last_day']=end
 df['final_lon']=X;df['final_lat']=Y
 df.to_csv(name+'_particles.csv.gz',index=False,float_format='%.5f')
 for rule,ok in {'near100':close<=100,'near150':close<=150,'near250':close<=250,'recent150':recent<=150,'early_discontinued':end<508}.items():df[rule]=ok
 g=df.groupby(['south','case'])[['near100','near150','near250','recent150','early_discontinued']].mean().reset_index()
 g.to_csv(name+'.csv',index=False)
 print(g.pivot(index='south',columns='case',values='near150').round(3))
if __name__=='__main__':
 setup();validate()
 simulate('main',400,300,.5,370)
 simulate('replicate',400,300,.5,2014)
 simulate('diffuse',250,1000,.5,2015)
 simulate('fine',200,300,.25,508)
