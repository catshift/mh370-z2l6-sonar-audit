import drift as d
import numpy as np
d.angles={'proxyL':(.012,20),'proxy0':(.012,0)}
def proxy(X,Y,T,e,n):
 ij=[np.broadcast_to(np.interp(T,d.t,np.arange(len(d.t))),X.shape),*d.coords(X,Y)]
 wij=[np.broadcast_to(T*4,X.shape),np.interp(-Y,-d.yw,np.arange(len(d.yw))),(X-d.xw[0])/1.875]
 u,b=[d.map_coordinates(a,ij,order=1,mode='nearest') for a in d.v]
 U,B=[d.map_coordinates(a,wij,order=1,mode='nearest') for a in d.w]
 # Approximate wave drift by 1.2% wind, plus 0.1 m/s. Scenario only.
 fac=1+.10/(.012*np.maximum(.01,np.hypot(U,B)))
 return u+(U*e-B*n)*fac,b+(B*e+U*n)*fac
if __name__=='__main__':
 d.setup();d.rate=proxy
 d.simulate('proxy',800,300,.5,120)
