"""Separate timing interventions from a change of best-fitting path.
Compare a forward simulation with a conditional refit, always holding out group d.
"""
import cruise as cr
import propagate as flight
from local_time import *
CLOCK=list(range(2050,2060))+list(range(2100,2121))
TARGETS=[2050,2110,2105,2115]
def settings(r,t):
    return timecase(r.fl,r.phase,r.family,r.slow,'d',t)
def baseline():
    d=pd.read_csv(ROOT/'fine_d.csv.gz')
    q=d[d.family.eq('both1')&d.stamp.isin(TARGETS)].sort_values(['score','case']).drop_duplicates('stamp')
    assert len(q)==len(TARGETS) and q.hold.eq('d').all()
    return q.sort_values('stamp').reset_index(drop=True)
def fixed(r,step):
    base=settings(r,r.stamp)
    M=np.array([MODES[r['mode']]])
    prm=np.array([r[base.limits()[0]].to_numpy(float)])
    ref,_,_,_,_,P=cr.segment(np.array([r.south]),M,base,prm,step=step,jobs=1)
    x,y,control=ref[0,0,:3]
    records=[]
    for t in CLOCK:
        h=settings(r,t);c=h.e.n.c
        times=h.cuts()
        legs=[flight.leg(TS[0],control,h.cruise(TS[0],P),h.altitude(TS[0]),M,**c.conditions())]+h.legs(P,M,times,control)
        z=flight.run(TS[0],x,y,legs,step=step,jobs=1)[:,np.searchsorted(times,TS)]
        assert not z[0,-1,15]
        heights=z[:,:,9].copy();heights[:,-1]=c.horizon
        bt,bf=link(TS,z[:,:,0],z[:,:,1],heights,z[:,:,3],z[:,:,4],state=SS,nom=nominal(c.plus),bias=150+c.bias)
        bt+=c.timing
        v=cr.resid(c,bt,bf,P,z)
        result={'anchor':r.stamp,'trial':t,'case':r.case,'step':step,
                'lon':z[0,-1,0],'south':-z[0,-1,1],
                'east_km':0.,'north_km':0.,'s_south':np.sum(v*v)}
        az,_,dist=GEOD.inv(r.lon,-r.south,result['lon'],-result['south'])
        result.update(shift_km=dist/1e3,east_km=np.sin(np.deg2rad(az))*dist/1e3,north_km=np.cos(np.deg2rad(az))*dist/1e3)
        for j,event in enumerate(EVENTS):
            if event!='2314':result['delay_'+event]=bt[0,j]-BT[j]
            if event!='0019':result['hz_'+event]=bf[0,j]-BF[j]
        if t==r.stamp:
            assert dist<2. and abs(result['delay_0019']-r.delay_0019)<.01
            assert abs(result['s_south']-r.s_south)<.01
        records.append(result)
    return records
def adjust(r):
    base=settings(r,r.stamp)
    seeds=initial(base,seeds=5)
    seeds=seeds[(seeds.south==r.south)&(seeds['mode']==r['mode'])]
    p=base.limits()[0]+['mode','south']
    start=pd.concat([seeds[p],r[p].to_frame().T],ignore_index=True)
    assert len(start)==6
    records=[]
    for t in CLOCK:
        h=settings(r,t)
        g=cr.fit(h,iterations=38,step=40.,turnstep=4.5,jobs=1,profile=True,start=start)
        g=losses(g,HOLDS2['d'])
        assert len(g)==1 and not g.flag.any()
        g['anchor']=r.stamp;g['trial']=t;g['case']=r.case
        g['fl']=r.fl;g['phase']=r.phase;g['slow']=r.slow
        if t==r.stamp:assert g.score.iloc[0]<r.score+.0001
        records.append(g)
    return pd.concat(records,ignore_index=True)
def apply():
    a=baseline()
    q=pd.DataFrame([w for _,r in a.iterrows() for ds in [40.,10.] for w in fixed(r,ds)])
    assert len(q)==len(CLOCK)*len(a)*2
    q.to_csv(ROOT/'paired_forward.csv',index=False,float_format='%.8f')
    print(q[(q.step==10)&q.trial.isin(TARGETS)][['anchor','trial','shift_km','delay_0019','s_south']].round(3).to_string(index=False),flush=True)
    p=pd.concat([adjust(r) for _,r in a.iterrows()],ignore_index=True)
    assert len(p)==len(CLOCK)*len(a)
    p.to_csv(ROOT/'paired_refit.csv',index=False,float_format='%.8f')
    print(p[p.trial.isin(TARGETS)][['anchor','trial','seed','score','delay_0019','loss_hold']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':apply()
