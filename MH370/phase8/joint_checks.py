"""Independently traverse the optimised track forward. Check entire C windows, endpoints and timing."""
from north_grid import *
from ga_check import nm,MEKAR
from fit import stepmat
from scipy.optimize import lsq_linear
def keys():
    return ['base','shift','slow','mix','base_adjust','shift_adjust','late_shift_adjust','later','across','across_adjust','fall','late_mix','late_mix_adjust','grid_fall','grid_late_mix_adjust',
        'S_angle0','S_angle2','S_angle3','S_angle4','S_both1','S_speed3','S_FL400','X_FL400_adjust',
        'first_out','first_out_shift','first_later','no_ga','north','shift_plusT','obs_plusT','S_NCEP']
def forward(q,n,step=3.,sample=()): # single case, preserve all event times
    v=q[params(n)[0]].to_numpy(float)
    c=n.c
    P=dict(zip(params(n)[0],v))
    S,M=np.array([q.south]),np.array([MODES[q['mode']]])
    a,x,z=calculation(S,M,n,v[None],step=80.,step_turn=9.,detail=True)
    d=P.get('descent',n.rate)
    kt=P['kt'];k2=kt-P.get('loss',0.)
    start=P['tm']-n.dur/2;end=P['tm']+n.dur/2
    u=P['az']
    turn0=c.pivot-45.;turn1=c.pivot+45.
    change=P.get('change',c.slope)
    mc=P['mach']
    mode=q['mode']
    breaks=[T0,TP,T0+100.,TP-100.,start,end,*TR,TC,TDROP,TRISE,TCLOSE,*TS]
    if ('turn' in P or 'change' in P or c.slope):breaks.extend([turn0,turn1])
    calls=BURSTS[BURSTS.channel=='C'].copy()
    times=np.unique(np.r_[breaks,calls.seconds.to_numpy(),np.asarray(sample)])
    assert times[0]==T0 and times[-1]==TS[-1]
    # Use the control recovered at turn exit. It is the direction at the start of the
    # post-turn segment, not an independent fit to any of the intervening waypoints.
    ctrl=x['a'][0,-1,2]
    outgs=x['tail'][0,7]/KTS
    psi=-x['da'][0]
    fn=[]
    for j,t in enumerate(times):
        r=times[max(0,j-1)]
        h=height(r,n,d);h2=height(t,n,d)
        if t<=TP:
            yaw=lambda b:u+P.get('detour',0.)*sidecurve(b)
            gs=lambda b:kt+(b-T0)/(TP-T0)*(k2-kt)
            az=yaw(r);turn=yaw(t)-yaw(r);sp=-gs(r);sp2=-gs(t);m='track'
        elif t<=start:az=u;sp=-k2;sp2=sp;m='track';turn=0.
        elif t<=end:
            p0=(r-start)/n.dur;p1=(t-start)/n.dur
            az=u+p0*psi;turn=(p1-p0)*psi
            sp=-(k2+p0*(outgs-k2));sp2=-(k2+p1*(outgs-k2));m='track'
        else:
            def mix(y):return np.clip((y-turn0)/90.,0.,1.)
            az=ctrl if r==end else 999.
            ratio=c.ratio if r>=TS[5] else 1.
            sp=(mc+change*(1-mix(r)))*ratio;sp2=(mc+change*(1-mix(t)))*ratio
            turn=-P.get('turn',0.)*(mix(t)-mix(r))
            m=mode
        fn.append(leg(t,az,sp,h,m,turn=turn,fl2=h2,speed2=sp2,**c.conditions()))
    actual=toframe(run(T0,q.xR,q.yR,fn,step=step,jobs=1)[0])
    actual['seconds']=times
    actual['fl']=height(times,n,d)
    actual['utc']=[utc(t) for t in times]
    reference=np.vstack([x['log'][0],x['call'][0],z[0]])
    index=np.searchsorted(times,np.r_[TR,TC,TS])
    eq=actual.iloc[index]
    error=GEOD.inv(eq.lon.values,eq.lat.values,reference[:,0],reference[:,1])[2]
    # Vertical rates are for the prescribed descent only. The later recovery is outside the call.
    vz=np.zeros_like(times)
    if d:
        ids=np.logical_and(times>TDROP,times<TRISE)
        t=times[ids]
        e=actual.loc[ids]
        h1=height(t-1,n,d);h2=height(t+1,n,d)
        if n.mid=='hydro':h1=h2=height(t,n,d)
        b=run(t,e.lon,e.lat,[leg(t-1,u,-k2,height(t,n,d),'track',fl2=h1,**c.conditions()),
                               leg(t+1,u,-k2,h1,'track',fl2=h2,**c.conditions())],step=1,jobs=1)
        vz[ids]=(b[:,1,9]-b[:,0,9])*500.
        if n.mid=='hydro':
            vz[ids]-=d*.00508*e.K.values/np.maximum(216.65,288.15-.0065*30.48*h1)*(1+e.km.values/6371.)**2
    level=actual.km.to_numpy(copy=True)
    if c.horizon>=0:level[-1]=c.horizon
    bias=150+c.bias+P.get('bias',0.)
    bt,bf=link(times,actual.lon.values,actual.lat.values,level,actual.u.values,actual.v.values,
               vz,bias=bias,nom=nominal(c.plus))
    actual['bto']=bt+c.timing
    actual['bfo']=bf
    actual['vz']=vz
    calls['model']=bf[np.searchsorted(times,calls.seconds.values)]
    calls['residual']=calls.model-calls.bfo
    calls['window']=np.where(calls.seconds<5000,1,2)
    info=dict(max_error=error.max(),end_error=error[-1],max_mach=actual.mach.max(),flag=int(actual.flag.max()),
        mach1822=actual.mach.iloc[0],mach1828=actual.mach.iloc[np.searchsorted(times,TP)],
        m_start=actual.mach.iloc[np.searchsorted(times,start)],m_end=actual.mach.iloc[np.searchsorted(times,end)],
        approx_tail_discontinuity=abs(ctrl-actual.control.iloc[np.searchsorted(times,end)]) if mode in ['track','geodesic'] else np.nan)
    for call,p in calls.groupby('window'):
        suffix='_c'+str(call)
        t=p.seconds-p.seconds.mean()
        z=p.residual
        pred=p.model
        sel=t.values<0
        info.update({k+suffix:v for k,v in dict(mean=z.mean(),spread=z.std(ddof=1),range=np.ptp(pred),observed=np.ptp(p.bfo),
            slope=np.polyfit(t,pred,1)[0],slope_obs=np.polyfit(t,p.bfo,1)[0],
            first=z.iloc[0],last=z.iloc[-1],early=z[sel].mean(),late=z[~sel].mean(),std_pred=pred.std(ddof=1)).items()})
    return actual,info,calls
def extra(q):
    # Distance and mean direction if we match a two-point approximation to 18:02 -- 18:22.
    pos=q.xR,q.yR
    aa={}
    for k,v in refpoints()[0].items():
        ang,back,d=GEOD.inv(*v,*pos)
        aa.update({a+'_'+k:b for a,b in dict(az=ang%360,nm=d/1852,kt=d/KTS/(T0-110.257),
              az_last=(back+180)%360,gap=d/1852-173.5).items()})
    aa.update({'nm_'+k:nm(v,pos) for k,v in REF.items()})
    aa.update(MEKAR_az=GEOD.inv(*MEKAR,*pos)[0]%360)
    return aa
def quadcheck():
    rng=np.random.default_rng(42420)
    n=300
    d=8
    A=rng.standard_normal((n,20,d));b=3*rng.standard_normal((n,20))
    l=-rng.random((n,d));u=rng.random((n,d))
    T=A.transpose(0,2,1)
    v=stepmat(T@A,(T@b[...,None])[...,0],l,u)
    w=np.stack([lsq_linear(a,h,bounds=(lo,hi),method='bvls',tol=1.e-13).x for a,h,lo,hi in zip(A,b,l,u)])
    assert abs(v-w).max()<1.e-8
    return dict(samples=n,worst=float(abs(v-w).max()))
def load():
    raw=pd.read_csv(ROOT/'north_free.csv')
    grid=pd.read_csv(ROOT/'north_grid.csv.gz')
    b=best(raw,('case','mode')).set_index(['case','mode']).sort_index()
    g=best(grid,('case','mode')).set_index(['case','mode']).sort_index()
    r=b.loc[g.index,['score','south','lon','near']].join(g[['score','south','lon','spread']],rsuffix='_grid')
    r['delta']=r.score_grid-r.score
    r.to_csv(ROOT/'north_grid_check.csv',float_format='%.7f')
    print('free & grid',len(raw),len(grid),'flag',grid.flag.value_counts().to_dict(),r.delta.describe().round(5).to_dict())
    print('misses',r.loc[r.delta<-.001,['score','south','near','delta']].round(4).to_string())
    a=best(pd.concat([raw,grid],ignore_index=True),('case',)).copy().set_index('case')
    a['utc']=a.tm.map(utc)
    a=a.join(pd.DataFrame([extra(q) for _,q in a.iterrows()],index=a.index))
    a.sort_index().to_csv(ROOT/'north_best.csv',float_format='%.7f')
    return a
def main():
    a=load()
    stats=quadcheck()
    allq=[];h=[];c=[]
    for key in keys():
        q=a.loc[key]
        n=menu()[key]
        # Include controls both at a regular cadence and the exact epochs.
        actual,info,calls=forward(q,n,step=2.,sample=np.arange(T0,TS[-1],45.))
        info['case']=key;info['mode']=q['mode'];info['south']=q.south;info['mean_test']=info['mean_c1']-q.call1
        info['end_test']=info['mean_c2']-q.c2
        calls['case']=key;actual['case']=key
        h.append(info);c.append(calls);allq.append(actual)
    g=pd.DataFrame(h)
    print(g[['case','max_error','flag','mean_c1','range_c1','spread_c1','mean_c2','range_c2','spread_c2','mean_test','end_test']].round(3).to_string(index=False))
    assert g.max_error.max()<500. and not g.flag.any()
    g.to_csv(ROOT/'north_forward.csv',index=False,float_format='%.7f')
    pd.concat(c).to_csv(ROOT/'north_calls.csv',index=False,float_format='%.7f')
    pd.concat(allq).to_csv(ROOT/'north_tracks.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    (ROOT/'active_bounds.json').write_text(json.dumps(stats,indent=2))
if __name__=='__main__':main()
