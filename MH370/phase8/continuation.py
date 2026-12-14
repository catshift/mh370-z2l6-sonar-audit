"""Paired BFO assumptions and conditional displacement. Not a flight dynamics reconstruction."""
from end_grid import *
def corner():
    s,h,kt,b,t,dk=horizontal(False)
    ix=np.unique(np.stack([s,h],axis=1),axis=0,return_inverse=True)
    x=bto_x(*ix[0].T)[ix[1].ravel()]
    out=[]
    for w,z in [(136.,17.),(17.,130.),(0.,130.),(136.,0.),(-16.,115.)]:
        for u,v in ERROR:
            q=solution(x,s,h,kt,b,t,dk,w,z,u,v)
            check({k:a[::1031] for k,a in q.items()})
            for mask,name in [(np.ones(len(x),bool),'all'),((s>=32)&(s<=39)&(b>=150.)&(b<=210.)&(kt>=250.),'south')]:
                report=bounds(q,mask)
                report['more_g']=np.sum(q['mean_g'][mask]>1.)
                out.append(dict(w1=w,w2=z,e1=u,e2=v,zone=name,**report))
    a=pd.DataFrame(out)
    a.to_csv(ROOT/'warm_stress.csv',index=False,float_format='%.7f')
    print(a.query("zone=='south'").groupby(['w1','w2']).agg(gmin=('mean_g_min','min'),gmax=('mean_g_max','max'),
        flat=('slowing','sum'),more=('more_g','sum'),n=('n','sum')).round(3))
def secs(h,v0,v1,t):
    # Downward speed changes linearly v0->v1 over t, then holds v1. h is metres.
    if not t:return h/v0
    d=(v0+v1)*t*.5
    first=2*np.minimum(h,d)/(v0+np.sqrt(np.maximum(0.,v0*v0+2*(v1-v0)*np.minimum(h,d)/t)))
    return first+np.maximum(0.,h-d)/v1
def positions():
    # For named profile points, retain their measured timing residual as the trial altitude is changed.
    items=[('A80',35.8888,91.6927),('A83',37.4991,89.2615),('S35',35.,float(bto_x(35.)))]
    out=[]
    for name,s0,x0 in items:
        delta=float(link(T1,x0,-s0,6.096,0.,0.)[0]-18400.)
        a=np.asarray(list(product([1.5,3.048,6.096,9.144,12.192],[250.,350.,430.,500.],[150.,180.,210.],WARM,ERROR)),dtype=object)
        h,k,b=[a[:,j].astype(float) for j in range(3)]
        w1,w2=np.array(list(a[:,3])).T
        e1,e2=np.array(list(a[:,4])).T
        x=bto_x(s0,h,delta)
        q=solution(x,s0,h,k,b,w1=w1,w2=w2,err1=e1,err2=e2)
        check(q)
        assert q['h2'].min()>0
        v=q['rate2']*SCALE
        for scenario,v1,dt in [('hold',v,0.),('faster5',v+q['mean_g']*G*5.,5.),('halve15',.5*v,15.)]:
            t=secs(q['h2']*1000.,v,v1,dt)
            u=np.minimum(t,dt)
            d=v*u+(v1-v)*u*u*.5/max(dt,1.)+v1*(t-u)
            assert np.max(abs(d-q['h2']*1000.))<1.e-6
            y,z,_=GEOD.fwd(q['x2'],-q['s2'],b,t*k*KTS)
            m=GEOD.inv(np.full(len(t),x0),np.full(len(t),-s0),y,z)[2]/1852.
            p=GEOD.inv(q['x'],-q['s'],y,z)[2]/1852.
            a0=pd.DataFrame(dict(site=name,case=scenario,source_s=s0,source_x=x0,delay=delta,lon1=x,alt=h,kt=k,b=b,
               w1=w1,w2=w2,e1=e1,e2=e2,rate1=q['rate1'],rate2=q['rate2'],h2=q['h2'],seconds2=t,
               cond_bound=500.*(DURATION+1000.*q['h2']/v)/3600.,from_first=p,from_centre=m,
               lon=y,south=-z))
            out.append(a0)
    a=pd.concat(out,ignore_index=True)
    assert (a.loc[a.case!='halve15','from_first']-a.loc[a.case!='halve15','cond_bound']).max()<1.e-4
    a.to_csv(ROOT/'continuations.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    v=a.groupby(['site','case','alt']).agg(n=('lon','size'),first_low=('from_first','min'),first_high=('from_first','max'),
        min_offset=('from_centre','min'),max_offset=('from_centre','max'),t_min=('seconds2','min'),t_max=('seconds2','max'),
        conditional=('cond_bound','max')).reset_index()
    v.to_csv(ROOT/'displacement.csv',index=False,float_format='%.8f')
    print(v.query("site=='S35' and case=='hold'").round(3).to_string(index=False))
    g=a.query("site=='S35' and kt==430 and b==180 and e1==0 and e2==0 and w1 in [0,136] and alt==6.096")
    print(g[['case','w1','rate2','seconds2','from_first','south']].round(3).to_string(index=False))
if __name__=='__main__':corner();positions()
