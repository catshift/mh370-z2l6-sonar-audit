"""Adjust the pre-arc Mach number alone or with ground track. Fix 00:19:29 position and FL.
Backward RK4 at every packet, original presentation weights. All five in parallel.
"""
from replay83 import *
obs=pd.read_csv(P.parent/'phase8'/'observations.csv')
obs=obs[obs.seconds.isin([6062.906,9664.904,13286.905,16881.906,18898.696,22259.928,T1])]
def calc(mas,km=90,forward=None,az=None):
    # Each column is a route. Several Mach numbers can be tested in the same integration.
    mult=len(mas)//5
    def rep(x):return np.tile(x,mult)
    fl=rep(level);br=rep(heading) if az is None else az
    def gs(t,xy):
        u,v,T=ncep(t,fl,xy)
        return vel(br,mas*np.sqrt(A*T),u,v)
    def f(t,z):return rates(z,gs(t,z))
    dest=np.array([rep(get('arc7_lon')),rep(get('arc7_lat'))])
    if forward is None:xy=dest.copy();t=T1;data=obs.iloc[::-1]
    else:xy=forward.copy();t=obs.seconds.iloc[0];data=obs
    residual=[]
    for b in data.itertuples():
        t1=b.seconds
        n=int(np.ceil(abs(t1-t)/km))
        if n:
            h=(t1-t)/n
            for j in range(n):
                a=f(t,xy);c=f(t+h*.5,xy+.5*h*a)
                d=f(t+h*.5,xy+.5*h*c);e=f(t+h,xy+h*d)
                xy+=h*(a+2*(c+d)+e)/6;t+=h
        t=t1
        bt,bf=sat.link(t,*xy,fl*.03048,*gs(t,xy))
        if b.channel!='C':residual.append((bt-b.bto_7820)/(43 if t==T1 else 29))
        if t!=T1:residual.append((bf-b.bfo)/(7 if b.channel=='C' else 4.3))
    return np.array(residual),xy,distance(dest,xy)
def orbit():
    rows=[]
    for v in sat.sat4:
        t=v[0];diff=otherpos(t)-v[1:4]
        rows.append(dict(utc=sat.utc(t),dx=diff[0],dy=diff[1],dz=diff[2],
                 space_km=np.linalg.norm(diff),radial_km=np.linalg.norm(otherpos(t))-np.linalg.norm(v[1:4])))
    pd.DataFrame(rows).to_csv(P/'ephem.csv',index=False,float_format='%.7f')
def run():
    orbit()
    q=mach.copy()
    for _ in range(3):
        m=np.tile(q,3)+np.repeat([-1.e-5,0.,1.e-5],5)
        a,x,y=calc(m)
        slope=(a[:,10:]-a[:,:5])/(2e-5)
        q-=(slope*a[:,5:10]).sum(axis=0)/(slope*slope).sum(axis=0)
    a,start,_=calc(q,45)
    b,end,d=calc(q,15,start)
    assert np.max(d)<10 and np.max(abs(a-b[[11,9,10,8,6,7,4,5,2,3,0,1]]))<.01
    out=pd.DataFrame(dict(rank=rank,mach=mach,refit=q,dlon=start[0]-lon,dlat=start[1]-lat,
                start_lat=start[1],start_lon=start[0],shift_km=distance(start,(lon,lat))/1000,
                backward=(a*a).mean(axis=0),forward=(b*b).mean(axis=0),miss_m=d))
    print(out.round(6).to_string(index=False))
    out.to_csv(P/'refit.csv',index=False,float_format='%.10f')
    h=heading.copy()
    for _ in range(5):
        m=np.tile(q,5)+np.repeat([-1.e-5,0.,1.e-5,0.,0.],5)
        v=np.tile(h,5)+np.repeat([0.,0.,0.,-.0005,.0005],5)
        a,_,_=calc(m,az=v)
        slope=np.array([(a[:,10:15]-a[:,:5])/(2e-5),(a[:,20:]-a[:,15:20])/.001])
        step=np.array([np.linalg.lstsq(slope[:,:,i].T,a[:,5+i],rcond=None)[0] for i in range(5)])
        q-=step[:,0]; h-=step[:,1]
    a,start,_=calc(q,45,az=h)
    b,end,d=calc(q,15,start,h)
    assert np.max(d)<10 and np.max(abs(a-b[[11,9,10,8,6,7,4,5,2,3,0,1]]))<.01
    out=pd.DataFrame(dict(rank=rank,mach=q,track=h,compensate=delta+heading-h,
                start_lat=start[1],start_lon=start[0],shift_km=distance(start,(lon,lat))/1000,
                backward=(a*a).mean(axis=0),forward=(b*b).mean(axis=0),miss_m=d))
    out['inbox']=out.mach.between(.76,.86)&out.track.between(172,202)&out.start_lat.between(-3,5.5)&out.start_lon.between(89.5,97.5)
    print(out.round(6).to_string(index=False))
    out.to_csv(P/'refit2.csv',index=False,float_format='%.10f')
if __name__=='__main__':run()
