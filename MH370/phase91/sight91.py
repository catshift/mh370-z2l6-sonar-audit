"""Crossings at the final paired fits, as aircraft and sea-level projections, in degrees."""
from link91 import *
def make():
    out=[]
    for a in pd.read_csv(P91/'fine.csv').itertuples():
        i=(int(a.tid),a.fl,a.slow)
        s,m,_,h=row(i)
        pars={k:np.array([getattr(a,k)]) for k in h.limits()[0]}
        p=np.column_stack(list(pars.values()))
        dt,x,y,dist=cross(i,p,2.)
        _,rev,_,_,us=cr.calc(s,m,h,p,step=2.,turnstep=.225,detail=True)
        b=r.query(h,m,pars,rev,t=op.t0+dt,start1941=us[:,0],step=2.,turnstep=.225)
        out.append(dict(ref=a.ref,utc=sat.utc(op.t0+dt[0]),lon=b[0,0],lat=b[0,1],h_m=b[0,9]*1000,
                        x=x[0],y=y[0],miss=dist[0],track=r.no.track(b)[0]%360))
    df=pd.DataFrame(out)
    print(df.query('ref==3 or ref==12').to_string(index=False))
    df.to_csv(P91/'sight.csv',index=False,float_format='%.10f')
if __name__=='__main__':make()
