from flight import *
f=pd.read_csv('profiles.csv')
# Back extension of the already fitted paths. Comparison only, not a radar observation.
x=f.lon1941.to_numpy().copy();y=f.lat1941.to_numpy().copy()
theta=(f.angle+f.early_delta).to_numpy()*r
st,ct=np.sin(theta),np.cos(theta)
head=(f.case=='heading').values;calm=(f.case=='calm').values
T0=sec('18:25:27');T=t[0]
minD=np.full(len(f),np.inf); bestT=minD.copy();bestGS=minD.copy()
def winds(T,y,x):
 a=met(T,y,x,350);b=met(T,y,x,400)
 return [np.where(f.case=='FL400',w,z) for w,z in zip(b,a)]
def rates(T,y,x):
 U,W,K=winds(T,y,x);U[calm]=0;W[calm]=0
 V=f.mach.values*np.sqrt(1.4*287.05*K)
 gs=U*st+W*ct+np.sqrt(V**2-(U*ct-W*st)**2)
 u=np.where(head,V*st+U,gs*st);v=np.where(head,V*ct+W,gs*ct)
 k=1-e2*np.sin(y*r)**2
 return v/(a*1e3*(1-e2)*k**-1.5*r),u/(a*1e3*k**-.5*np.cos(y*r)*r)
times=np.r_[np.linspace(T,sec('18:39:53'),45),np.linspace(sec('18:39:53'),sec('18:28:15'),72)[1:]]
for t1 in times[1:]:
 dt=t1-T;dy,dx=rates(T,y,x)
 dy,dx=rates(T+dt/2,y+dt*dy/2,x+dt*dx/2)
 x+=dx*dt;y+=dy*dt;T=t1
 if T>sec('18:39:53'):continue
 for gs in np.arange(400,521,10):
  X0,Y0,_=geod.fwd(95.8,6.9,296,gs*(T-T0)*1852/3600)
  D=np.hypot((x-X0)*110.5,(y-Y0)*110.6)
  improved=D<minD;minD[improved]=D[improved];bestT[improved]=T;bestGS[improved]=gs
f['join_miss_km']=minD;f['turn_min_after_18']=bestT/60;f['inbound_kt']=bestGS
f['score_with_call']=f.score+(f.holdout2314_hz/7)**2
f=f[['case','lat','lon','mach','angle','score','isa_margin_min','holdout2314_hz','join_miss_km','turn_min_after_18','inbound_kt','score_with_call']]
f.to_csv('routecheck.csv',index=False,float_format='%.5f')
print(f.groupby('case',sort=False).head(1).round(2).to_string(index=False))
for case in ['base','turn','turnFuel']:
 g=f[f.case==case]
 print(case,'within 50 km of joins',g[g.join_miss_km<=50].lat.to_list(),'incl phone',g.loc[g.score_with_call.idxmin(),'lat'])
 print(g[g.lat.isin([-34.25,-35,-36,-37,-37.5,-37.75,-38.25])].round(2).to_string(index=False))
d=json.load(open('drift-ensemble.json'))
rows=[]
for m in d['members']:
 X,W=np.array(m['rows']).T
 rows.append([m['id'],X[W.argmax()],X@W/W.sum(),m['skill']['undrogued_180d_error_km']])
pd.DataFrame(rows,columns=['source','peak_lat','mean_lat','buoy_error_180d_km']).to_csv('drift_check.csv',index=False)
