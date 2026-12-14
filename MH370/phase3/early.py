from drift import *
from pyproj import Geod
g=Geod(ellps='WGS84')
d=pd.read_csv('profiles.csv')
p=d[(d.case.isin(['turnFuel','base','turn']))&(-d.lat).isin(lats)].copy()
p['south']=-p.lat
p=p[['south','case','lat1941','lon1941','holdout2314_hz','score','isa_margin_min']]
# Sample 18:39:58 position is an assumption from Ashton table 9, NOT a radar fix.
T=61+5/60
X=p.lon1941.values;Y=p.lat1941.values
az,_,dist=g.inv(np.full_like(X,94.4),np.full_like(Y,7.5),X,Y)
p['direct_nm']=dist/1852
p['required_direct_gs_kt']=dist/1852/(T/60)
p['bearing_deg']=az%360
p['extra_min_480']=T-p.direct_nm/480*60
q=[]
for angle in range(0,360,15):
 for rad in [0,50,100]:
  x,y,_=g.fwd(94.4,7.5,angle,rad*1000)
  for speed in [440,480,520]:
   q.append(T-g.inv(np.full_like(X,x),np.full_like(Y,y),X,Y)[2]/1852/speed*60)
p['min_extra']=np.min(q,axis=0);p['max_extra']=np.max(q,axis=0)
p.to_csv('early_route.csv',index=False,float_format='%.4f')
print(p[p.case=='turnFuel'].sort_values('south').round(1).to_string(index=False))
