from gaps import *
_,_,(a,m,b,s,x,y)=getarea('ridge',93.84,-34.52,14)
stats=[]
for i in (-38,-19,0,19,38):
 for j in (-38,-19,0,19,38):
  r=np.roll(s,(i,j),axis=(0,1));stats.append([i*7.872,j*7.872,np.mean(r[m]>15)*100,np.mean(r[b]>15)*100])
pd.DataFrame(stats,columns=['shift_row_m','shift_col_m','pct_steep_blank','pct_steep_largest']).to_csv('alignment.csv',index=False)
print('min med max',np.percentile(np.array(stats)[:,2:],[0,50,100],axis=0))
from pyproj import Geod
g=Geod(ellps='WGS84')
f=pd.read_csv('profiles.csv')
z=f[f.case.isin(['base','turn','turnFuel','bias+4','bias-4'])].groupby('case').head(1)
print(z[['case','mach','angle','early_delta','lat','lon','expected_level0019_hz']].to_string(index=False))
print('min max BFO',f.expected_level0019_hz.min(),f.expected_level0019_hz.max())
