"""Forward integration of cruise alternatives; check a cheap fitting criterion against a denser fuel budget."""
from cruise_grid import *
import fuel_run as fuel
def forward_sample(h,q,dt=45.,step=4.,whole=False):
    e=h.e;n=e.n;c=n.c
    P={k:q[k] for k in h.limits()[0]}
    pp=np.array([list(P.values())],'d')
    S=np.array([q.south]);M=np.array([MODES[q['mode']]])
    w,x,z,tt,a=calc(S,M,h,pp,6,80.,9.,True)
    assert abs(w.score.iloc[0]-q.score)<.0005
    az=q.az
    k=q.kt-P.get('loss',0.)
    tm=q.tm
    before=tm-n.dur*.5
    after=tm+n.dur*.5
    change=-x['da'][0]
    ks=x['tail'][0,7]/KTS
    d=P.get('descent',n.rate)
    times=np.unique(np.r_[TP,before,after,TDROP,TRISE,TCLOSE,TC,TS[0],np.arange(TP,TS[0],dt)])
    legs=[]
    for r,t in zip(np.r_[TP,times[:-1]],times):
        if t<=before:
            cur=leg(t,az,-k,height(r,n,d),'track',fl2=height(t,n,d),**c.conditions())
        elif t<=after:
            lo=(r-before)/n.dur;hi=(t-before)/n.dur
            cur=leg(t,az+lo*change,-(k+(ks-k)*lo),height(r,n,d),'track',
                         (hi-lo)*change,height(t,n,d),-(k+(ks-k)*hi),**c.conditions())
        else:
            cur=leg(t,x['a'][0,-1,2] if r==after else 999.,q.mach+P.get('change',0.),
                        height(r,n,d),q['mode'],fl2=height(t,n,d),**c.conditions())
        legs.append(cur)
    north=run(TP,x['log'][0,-1,0],x['log'][0,-1,1],legs,step,jobs=1)[0]
    v=north[-1]
    extra=np.arange(TS[0],TS[-1],dt)
    more=np.unique(np.r_[h.cuts(),TARGET,extra])
    controls=h.legs(P,MODES[q['mode']],more,v[2])
    south=run(TS[0],v[0],v[1],controls,step,jobs=1)[0]
    south[:,13:15]+=v[13:15]
    path=toframe(np.concatenate([north,south]))
    path['seconds']=np.r_[times,more[1:]]
    path['fl']=np.r_[height(times,n,d),h.altitude(more[1:])]
    assert path.flag.max()==0 and path.seconds.is_unique and path.seconds.is_monotonic_increasing
    subset=path.iloc[np.searchsorted(path.seconds,TS)]
    rx=GEOD.inv(subset.lon.values,subset.lat.values,a[0,:,0],a[0,:,1])[2]
    diff_mach=abs(subset.mach.values-a[0,:,5])
    info=dict(case=q['case'],horizontal_max=np.max(rx),horizontal_end=rx[-1],mach_max=np.max(diff_mach),
              high_mach=path.mach.max(),low_mach=path.mach.min(),distance=path.ground_dist.iloc[-1],
              ground_1941=v[13],height0019=path.km.iloc[-1],mass0=h.initial)
    path['case']=q['case']
    return info,path
def check_same():
    out=[]
    for key in ('base','angle1','both1','speed3','angle3'):
        e=design('shift','none',key)
        S,M,R=np.meshgrid(np.array([25.,30.,32.,34.,37.,39.]),np.arange(5),np.arange(4),indexing='ij')
        S,M,R=[v.ravel() for v in [S,M,R]]
        p=e.init(S,M,R)
        a=evaluate(S,M,e,p);b=calc(S,M,Flight(e),p)
        out.append(dict(family=key,n=len(a),maximum=np.max(abs(a-b)),rmse=np.mean((a-b)**2)**.5))
    q=pd.DataFrame(out)
    print(q)
    assert q.maximum.max()<1.e-7
    q.to_csv(ROOT/'cruise_identity.csv',index=False)
def verify(rows,spec):
    cache=CACHE/'replay';cache.mkdir(exist_ok=True)
    checks=[];traces=[]
    for j,q in rows.iterrows():
        h=build(**spec[q['case']])
        info,path=forward_sample(h,q)
        checks.append(info)
        traces.append(path)
    c=pd.DataFrame(checks)
    print('agreement',c.horizontal_max.max(),c.mach_max.max(),flush=True)
    assert c.horizontal_max.max()<75.
    base=rows.set_index('case')
    c=c.set_index('case')
    # Reuse flight integration for independent dynamic, level and alternative corrections.
    budgets=fuel.budget_options()
    for key in ['standard','table','mach2','no_temp','grid','via_range','quadratic']:
        frames=[]
        for j in range(0,len(traces),35):
            frames.append(fuel.burn(traces[j:j+35],budgets[key]))
        a=pd.concat(frames,ignore_index=True)
        c[key]=a.eq_min.values
        if key=='standard':
            c['kg_dense']=a.required.values;c['extrapolate']=a.outside.values;c['gap_dense']=a.gap.values
            c['peak_bank']=a.max_slope.values;c['peak_acc']=a.maxacc.values;c['min_thrust']=a.min_thrust.values
    corr=[]
    for i,q in base.iterrows():
        h=build(**spec[i])
        if h.scale!=1. or h.initial!=F0 or h.temperature!=.003:
            k=replace(budgets['standard'],scale=h.scale,fuel=h.initial,temp=h.temperature)
            b=fuel.burn([traces[base.index.get_loc(i)]],k)
            corr.append(b.eq_min.iloc[0])
        else:corr.append(c.loc[i,'standard'])
    c['same_budget']=corr
    c['error']=c.same_budget-base.slack
    c['score_dense']=base.fit+np.where(base.fuel>0,(c.same_budget/np.maximum(1.,base.fuel))**2+(c.gap_dense/.01)**2,0.)
    c['family']=base.family;c['south']=base.south;c['lon']=base.lon;c['test']=base.test
    c.to_csv(ROOT/'cruise_replay.csv',float_format='%.7f')
    print('errors',c.error.abs().describe().round(3).to_dict(),flush=True)
    print(c.loc[c.score_dense.nsmallest(6).index,['score_dense','south','same_budget','error']].round(3).to_string())
    # Small numerical series for downstream map and independent review.
    keep=base.index[((base.tag.isin(['L300','L350','L390','S2']))&(base.test=='normal'))|((base.test=='normal')&base.tag.str.startswith('S')&base.family.eq('angle1')&(base.fuel==15))]
    pd.concat([traces[base.index.get_loc(i)] for i in keep],ignore_index=True).to_csv(
        ROOT/'cruise_tracks.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':
    check_same()
    rows=pd.read_csv(ROOT/'cruise_best.csv')
    verify(rows,designs())
