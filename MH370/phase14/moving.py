"""Kinematic consistency, allowing horizontal motion after 00:19:29.
For a release time t, the putative source is c*(arrival-t) from the station.
Compute shortest geodesic from that point to the allowed timing arc.
"""
from arrival import *
from scipy.optimize import brentq
def best(u,v,ft,srange=(20.,41.)):
    s,x=nodes(ft)
    lo,hi=srange
    def f(t):return GEOD.inv(float(u),float(v),float(np.interp(t,s,x)),-float(t))[2]
    r=minimize_scalar(f,bounds=(lo,hi),method='bounded',options={'xatol':1.e-7})
    # Safeguard region bounds
    j=min([r.x,lo,hi],key=f)
    return f(j),j
def ray(b,d,site=SITE):return GEOD.fwd(*site,b,d)[:2]
def eval_time(t,b,delta,c,ft,site=SITE):
    u,v=ray(b,c*(delta-t),site)
    d,s=best(u,v,ft)
    return d,s,u,v
def span(p,b,c,ft,vmax,extra,site=SITE,clock=0.):
    duration=p.t+clock-T0
    rate=vmax*1852./3600.
    def f(t):return eval_time(t,b,duration,c,ft,site)[0]-rate*t-extra*1852.
    # Bracket using the exact crossing when available plus end caps and intermediate times.
    distance,s0,_=cross(b,ft,site)
    center=duration-distance/c
    tx=np.linspace(0.,duration,30)
    if np.isfinite(center) and 0.<center<duration:tx=np.sort(np.r_[tx,center])
    ys=np.array([f(t)for t in tx])
    k=ys.argmin()
    opt=minimize_scalar(f,bounds=(tx[max(k-1,0)],tx[min(k+1,len(tx)-1)]),method='bounded')
    if opt.fun<ys[k]:
        pos=np.searchsorted(tx,opt.x)
        tx=np.insert(tx,pos,opt.x);ys=np.insert(ys,pos,opt.fun)
    yes=np.where(ys<=0.)[0]
    z=dict(tag=p.tag,utc=p.utc,az=b,ft=ft,c=c,kt=vmax,pad_nm=extra,clock=clock,
           shift_x=site[0]-SITE[0],shift_y=site[1]-SITE[1],no_motion_sec=center,arc_s=s0,
           deficit_nm=ys.min()/1852.,at_zero_nm=(ys[0]/1852.)+extra)
    if not len(yes):return z
    l= yes[0];h=yes[-1]
    t1=tx[0] if not l else brentq(f,tx[l-1],tx[l])
    t2=tx[-1] if h+1==len(tx) else brentq(f,tx[h],tx[h+1])
    d,s,u,v=eval_time(t1,b,duration,c,ft,site)
    z.update(first_sec=t1,last_sec=t2,start_s=s,point_lon=u,point_lat=v,arc_dist_nm=d/1852.)
    assert d<=rate*t1+extra*1852.+.1
    return z
def main():
    d=published()
    rows=[]
    for p in d.itertuples():
        for c,kt,ex in product([1486.,1500.],[250,500,600],[0.,5.]):
            rows.append(span(p,p.bearing,c,20000,kt,ex))
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'moving.csv',index=False,float_format='%.6f')
    print(q.query('kt==500 and c==1500 and pad_nm==0 and first_sec==first_sec')[['utc','az','first_sec','last_sec','start_s','arc_dist_nm']].round(1).to_string(index=False),flush=True)
    # Corners designed to favor an early arrival at 306 degrees, plus opposite endpoints.
    rows=[]
    for p in d.query("bearing==306.18 and source=='Table1'").itertuples():
        for ft,c,angle,dx,dy in product(FTS,[1430.,1570.],[-3.,-1.,0.,1.,3.],[-.05,.05],[-.05,.05]):
            rows.append(span(p,p.bearing+angle,c,ft,600,5.,(SITE[0]+dx,SITE[1]+dy),-5.))
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'wide_motion.csv',index=False,float_format='%.6f')
    print('minimum',a.first_sec.min(),'maximum',a.first_sec.max(),flush=True)
if __name__=='__main__':main()
