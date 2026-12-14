from known import *
from scipy.ndimage import gaussian_filter,uniform_filter
def features(im,x,y,lons,lats):
 step=(lons[1]-lons[0])*111320*np.cos(np.radians(y))
 xcoords=(lons-x)*111320*np.cos(np.radians(y))
 ycoords=(lats-y)*111320
 I=im[:,:,1].astype(float);ok=(im[:,:,3]==255).astype(float)
 def average(m,scale):
  q=round(scale/step)
  return uniform_filter(m,size=q*2+1,mode='constant')
 # Small vs broad contrast and within-cell texture of rendered green channel.
 def mean(scale):return average(I*ok,scale)/np.maximum(.001,average(ok,scale))
 M=mean(55);L=mean(200)
 score=np.abs(M-L)
 texture=np.sqrt(np.maximum(0,average(ok*I*I,55)/np.maximum(.001,average(ok,55))-M*M))
 valid=(average(ok,200)>.98)&(average(ok,55)>.98)
 return xcoords,ycoords,score,texture,valid
def evaluate():
 out=[]
 for name,x,y in targets():
  a,X,Y=square(x,y)
  x0,y0,s,t,v=features(a,x,y,X,Y)
  D=np.hypot(y0[:,None],x0[None,:])
  ref=(D>=250)&(D<=500)&v
  near=(D<=75)&v
  data=[name,x,y,round(float(v[D<=75].mean()),4),round(float(v[(D>=250)&(D<=500)].mean()),4)]
  for q in (s,t):
   if v[D<=75].mean()>.8 and v[(D>=250)&(D<=500)].mean()>.6:
    med=np.median(q[near])
    data.extend([med,np.mean(q[ref]<=med)*100])
   else:data.extend([np.nan,np.nan])
  out.append(data)
 d=pd.DataFrame(out,columns=['name','lon','lat','near_valid','control_valid','contrast','contrast_rank','texture','texture_rank'])
 d.to_csv('sonar_benchmark.csv',index=False)
 print(d.head(2).to_string(index=False))
 print('contacts only',d.iloc[2:].dropna().shape)
 print(d.iloc[2:].dropna().sort_values('contrast_rank',ascending=False).head(7).to_string(index=False))
 print('top 5%',(d.iloc[2:][['contrast_rank','texture_rank']]>=95).sum())
if __name__=='__main__':evaluate()
