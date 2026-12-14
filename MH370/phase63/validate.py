"""Two sets of positive controls: retained reconstructions and independently constructed paths."""
from angles import *
def recorded():
    z=[]
    sites=extra_sites().set_index('id')
    for origin in ['phase61/ends','phase17/bridge_finebend','phase17/bridge_slowbend','phase17/bridge_direct']:
        a=pd.read_csv(P.parent/(origin+'.csv.gz'))
        for r in a[a.best<=2].itertuples():
            x,y=sites.loc[r.id,['lon','lat']]
            # The T1->T2 leg and the last leg start with the same numerical bearing.
            # Include the small change from not parallel transporting that bearing at T2.
            x2,y2,back=G.fwd(r.x,-r.s,r.b,r.kt*co.KTS*co.DURATION)
            x3,y3,_=G.fwd(x2,y2,r.b,r.time*r.kt*co.KTS)
            residual=G.inv(x3,y3,x,y)[2]
            assert residual<.1
            swing=abs((back-r.b)%360-180)
            mode='both' if r.best<=1 else 'both2'
            fpm=r.h2*1000/(r.time*FPM)
            kt=max(r.v0,r.kt)
            max_ang=abs(r.angle)+swing
            val,c1,c2=bound_one(x,y,r.h2,r.h2,mode,kt,.0001,fpm,r.h0)
            assert val<=max_ang+.001,(origin,r.id,r.group,val,max_ang)
            z.append(dict(source=origin,id=r.id,group=r.group,mode=mode,kt=kt,fpm=fpm,
                   known=max_ang,bound=val,margin=max_ang-val,error_m=residual))
    t=pd.DataFrame(z)
    t.to_csv(P/'check.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    print('recorded',len(t),t.bound.gt(0).sum(),t.bound.max(),t.margin.min())
def generate(mode,n=2500,seed=631):
    # Data generated from these models are validation cases only, not MH370 hypotheses.
    rng=np.random.default_rng(seed)
    rnd=lambda lo,hi:rng.uniform(lo,hi,n)
    h0=rnd(7,12.192)
    h=rnd(.4,12.192)
    kt=rnd(390,550);speed=kt*co.KTS
    b0=18040+rnd(-1,1)*29*(2 if mode.endswith('2') else 1)
    _,bc,bw=RULES[mode]
    b=bc+rnd(-1,1)*bw
    y=rnd(-39.8,-23.)
    x=90+1.4*(y+36.)
    def f(lon):return sat.link(co.T2,lon,y,h,0.,0.)[0]-b
    for _ in range(6):
        z=f(x);x-=.0001*z/(f(x+.0001)-z)
    assert abs(f(x)).max()<1e-5
    # Choose a time-11 position by rotating the previous geodesic around time 2.
    p,_,e,l,_=sat.frame(x,y,h)
    axis=np.degrees(np.arctan2(sat.dot(S-p,e),sat.dot(S-p,l)))
    sign=rng.choice([-1,1],n)
    def prev(da):
        xp,yp,_=G.fwd(x,y,axis+sign*da,speed*(co.T2-T))
        return sat.link(T,xp,yp,h0,0.,0.)[0]-b0
    lo=np.zeros(n);hi=np.full(n,120.)
    valid=(prev(lo)<=0.)&(prev(hi)>=0.)
    for _ in range(36):
        a=(lo+hi)/2
        low=prev(a)<0.
        lo[low]=a[low];hi[~low]=a[~low]
    assert valid.sum()>n*.9 and abs(prev(a)[valid]).max()<1.e-5
    before=axis+sign*a+180
    after=before+rnd(-180.,180.)
    second=rnd(-55,55)
    second[::2]=0.
    fpm=rnd(5000.,22000.)
    dist=speed*h*1000/(fpm*FPM)
    part=rnd(.05,.99)
    midx,midy,bearing=G.fwd(x,y,after,part*dist)
    endx,endy,_=G.fwd(midx,midy,bearing+180+second,(1-part)*dist)
    err=rnd(0.,5.);err[::3]=0.
    ex,ey,_=G.fwd(endx,endy,rnd(0,360),err*1000)
    turn=abs(after-before)+abs(second)
    take=[]
    for i in np.where(valid)[0]:
        lb,_,_=bound_one(ex[i],ey[i],h[i],h[i],mode,kt[i],err[i],fpm[i],h0[i])
        take.append((turn[i],lb))
    u,v=np.array(take).T
    assert np.all(v<=u+.000001)
    return dict(mode=mode,n=n,matched=len(u),positive=(v>0).sum(),max_bound=max(v),above90=(v>90).sum(),
                least_slack=np.min((u-v)[v>0]),max_excess=max(v-u))
if __name__=='__main__':
    recorded()
    t=pd.DataFrame([generate(k) for k in MODES])
    t.to_csv(P/'synthetic.csv',index=False,float_format='%.8f')
    print(t.round(4).to_string(index=False))
