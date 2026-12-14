from benchmark import *
# Same operator at target and comparison positions at two fixed ranges, all circular patches.
def matched():
 out=[]
 for name,x,y in targets():
  a,X,Y=square(x,y);xx,yy,c,t,ok=features(a,x,y,X,Y)
  for R in [40,75,120]:
   for tag,M in [('contrast',c),('texture',t)]:
    def region(dx,dy):
     ii=np.flatnonzero(abs(yy-dy)<=R);jj=np.flatnonzero(abs(xx-dx)<=R)
     sl=np.ix_(ii,jj);mask=(yy[ii,None]-dy)**2+(xx[None,jj]-dx)**2<=R**2
     val=mask&ok[sl]
     return np.median(M[sl][val]) if val.sum()>=.8*mask.sum() else np.nan
    val=region(0,0)
    vals=np.array([region(r*np.cos(th),r*np.sin(th)) for r in (280,430) for th in np.arange(16)*np.pi/8])
    n=np.sum(np.isfinite(vals));pct=100*np.sum(vals<=val)/n if n>=20 and np.isfinite(val) else np.nan
    out.append([name,R,tag,val,n,pct])
 df=pd.DataFrame(out,columns=['id','radius_m','metric','score','valid_controls','percentile'])
 df.to_csv('sonar_matched.csv',index=False,float_format='%.4f')
 print(df.head(12));print(df.iloc[12:].groupby(['metric','radius_m']).percentile.agg(['count',lambda a:(a>=95).sum()]))
if __name__=='__main__':matched()
