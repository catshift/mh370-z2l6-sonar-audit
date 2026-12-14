"""Route-level endurance budget, conditionally starting at Boeing Arc 1. Time in seconds since 18:00."""
from fuel_ap import *
from dataclasses import dataclass,replace,asdict
import math
@dataclass(frozen=True)
class Budget:
    method:str='matched'
    # matched = constrain level-flight endurance cell by cell, with OpenAP for mass and dynamics
    # table = direct inverse endurance; others regressions on the aircraft-specific table
    table:str='hours'
    interp:str='linear'
    engine:str='Trent 892'
    wave:bool=False
    true_tas:bool=False
    temp:float=.003
    turn:bool=True
    motion:bool=True
    fuel:float=F0
    zfw:float=ZFW
    scale:float=1.
    taf:float=1.
    stop:float=TARGET
    step:float=40.
    iterations:int=6
@lru_cache(None)
def envelope(target,method):return Range(target,method)
def midpoint(series):return (series[:,1:]+series[:,:-1])/2
def series(paths,k):
    T=np.linspace(REFERENCE,k.stop,int(np.ceil((k.stop-REFERENCE)/k.step))+1)
    dt=T[1]-T[0]
    cols=['fl','km','mach','tas','K','gs','heading']
    raw=np.stack([np.stack([np.interp(T,a.seconds,a[s]) for s in cols]) for a in paths])
    a,h,m,v,t,gs,y=raw.transpose(1,0,2)
    fl=midpoint(a);mach=midpoint(m);tas=midpoint(v)/KNOT;temp_air=midpoint(t)
    ideal=temp(fl)
    speed=isa(fl)*mach
    if k.true_tas:speed=tas
    # Only use true airspeed in standardized thrust if specifically requested.
    kgtemp=1.+k.temp*(temp_air-ideal)*(1+.2*mach**2)
    # Turn slope from actual heading, not the displayed control angle.
    da=np.diff(np.unwrap(np.radians(y),axis=-1),axis=1)
    bank=np.arctan((da/dt)*midpoint(v)/9.80665)
    vs=(np.diff(h,axis=1)*1.e3/dt)/.00508
    acc=np.diff(v,axis=1)/dt
    gamma=np.arctan2(vs*.00508,midpoint(v))
    emach=speed/isa(fl)
    dur,gap,lo,hi=envelope(k.table,k.interp).predict(emach,fl,True)
    return dict(T=T,dt=dt,fl=fl,km=midpoint(h),mach=mach,pressure_mach=emach,tas=tas,speed=speed,deg=bank*180/np.pi,
                kt=midpoint(gs)/KNOT,bank=bank,vs=vs,acc=acc,gamma=gamma,temperature=temp_air,
                excess=temp_air-ideal,cf=kgtemp,dur=dur,gap=gap,lo=lo,hi=hi)
def burn(paths,k=Budget(),trace=False):
    a=series(paths,k)
    dt=a['dt']
    f=engine(k.engine,k.wave)
    fl=a['fl'];v=a['speed'];m=a['pressure_mach'];dur=a['dur']
    g=9.80665
    gamma=a['gamma'] if k.motion else np.zeros_like(m)
    vs=a['vs'] if k.motion else np.zeros_like(m)
    acc=a['acc'] if k.motion else np.zeros_like(m)
    bank=a['bank'] if k.turn else np.zeros_like(m)
    cf=a['cf']*k.scale
    N=len(paths)
    # Scale is an unknown common degradation or atmospheric error. Table 4 already
    # includes the performance of this aircraft; do NOT multiply by another 1.5% by default.
    def thrust(w):
        z=w/np.cos(bank)
        D=f.drag.clean(z.ravel(),v.ravel(),(100.*fl).ravel(),vs.ravel())
        demand=np.asarray(D).reshape(fl.shape)+w*(g*np.sin(gamma)+acc)
        ff=np.asarray(f.at_thrust(demand.ravel())).reshape(fl.shape)
        return ff,demand
    if k.method=='matched':
        factor0=endurance(f,fl,v,12)/dur
    elif k.method=='table':
        factor0=1.
    else:factor0=factor(fl,m,k.engine,k.wave,k.method)
    total=k.stop-REFERENCE
    t=((a['T'][:-1]+a['T'][1:])/2-REFERENCE)/total
    mid_fuel=k.fuel*(1.-t[None,:])*np.ones_like(m)
    for it in range(k.iterations):
        mass=k.zfw+np.clip(mid_fuel,0.,k.fuel)
        flow,thrust_n=thrust(mass)
        if k.method=='table':
            # crude level table, optionally compared with an excess allowance for climbing.
            extra=45.*(np.maximum(0.,vs)*60./1000.) if k.motion else 0.
            demand=(F0/dur+extra)*cf/3600.
        else:
            demand=flow*factor0*cf
        used=np.cumsum(demand*dt,axis=1)
        new=k.fuel-(used-demand*dt/2)
        delta=np.max(abs(mid_fuel-new),axis=1)
        mid_fuel=new
    surplus=k.fuel-used[:,-1]
    x=np.argmax(used>=k.fuel,axis=1)
    # Excess is expressed in minutes at the profile's average rate. Do not extrapolate crash times.
    mins=total/60.*(k.fuel/used[:,-1]-1.)
    avg=lambda v:np.mean(v,axis=1)
    high=lambda v:np.max(v,axis=1)
    air=avg(a['tas'])*total/3600
    ground=avg(a['kt'])*total/3600
    result=pd.DataFrame(dict(available=k.fuel,required=used[:,-1],surplus=surplus,eq_min=mins,
                    flow=avg(demand)*3600,err_kg=delta,gap=high(a['gap']),outside=avg(a['gap']>1.e-6),
                    min_thrust=thrust_n.min(1),max_thrust=high(thrust_n),max_slope=high(abs(a['deg'])),
                    maxacc=high(abs(a['acc'])),peakfpm=high(vs),minfpm=vs.min(1),maxmach=high(a['mach']),
                    temp=avg(a['excess']),tcf=avg(cf),mean_fl=avg(fl),mean_tas=avg(a['tas']),air_nm=air,ground_nm=ground))
    if trace:
        a.update(fuel=mid_fuel,flow=demand*3600,used=used,mass=mass,thrust=thrust_n)
        return result,a
    return result
def budget_options():
    return dict(standard=Budget(),table=Budget('table',motion=False,temp=0.),temp_table=Budget('table',motion=False),
        climb_table=Budget('table'),range_table=Budget('table',table='time_range',motion=False,temp=0.),
        alt_table=Budget('table',motion=False,temp=0.,true_tas=True),
        openap=Budget('raw',temp=0.,true_tas=True),common=Budget('global_mean'),level=Budget('level'),
        mach2=Budget('mach2'),quadratic=Budget('quadratic'),curve=Budget(interp='pchip'),via_range=Budget(table='time_range'),
        local_speed=Budget(true_tas=True,temp=0.),no_temp=Budget(temp=0.),no_turn=Budget(turn=False),no_motion=Budget(motion=False,turn=False),
        lean=Budget(scale=.98),rich=Budget(scale=1.02),fuel_low=Budget(fuel=F0-1000.),fuel_high=Budget(fuel=F0+1000.),
        wave_drag=Budget(wave=True),other=Budget(engine='Trent 895'),early=Budget(stop=TARGET-180.),late=Budget(stop=TARGET+90.),
        grid=Budget(step=15.,iterations=9))
def data():
    d=pd.read_csv(ROOT/'early_tracks.csv.gz')
    paths=dict(tuple(d.groupby('case')))
    # Add the full-signal best fits from the independent selection loop.
    if (ROOT/'predict_full.csv.gz').exists():
        from early_tracks import replay
        from predictive import design
        q=pd.read_csv(ROOT/'predict_full.csv.gz')
        z=q[(q.hold=='none')&(q.rule.isin(['base','angle1','both1']))].sort_values('score').drop_duplicates(['scenario','rule'])
        for _,r in z.iterrows():
            e=design(r.scenario,r.hold,r.rule)
            p,info,c=replay(r,e)
            paths[r.scenario+'_'+r.rule+'_full']=p
    return paths
def test_level():
    p=pd.read_csv(ROOT/'table4.csv').query('fl>=250')
    rows=[]
    for i,r in p.iterrows():
        a=pd.DataFrame(dict(seconds=[REFERENCE,REFERENCE+40000.],fl=r.fl,km=r.fl*.03048,mach=r.via_tas,
                            tas=r.tas*KNOT,K=temp(r.fl),gs=r.tas*KNOT,heading=180.))
        z=burn([a],Budget(stop=REFERENCE+3600*r.hours,iterations=10))
        rows.append(dict(fl=r.fl,tas=r.tas,hours=r.hours,resid_kg=z.surplus.iloc[0],iteration=z.err_kg.iloc[0]))
    b=pd.DataFrame(rows)
    b.to_csv(ROOT/'fuel_unit.csv',index=False,float_format='%.8f')
    print('uniform residual',b.resid_kg.abs().max(),flush=True)
    assert b.resid_kg.abs().max()<.1
def main():
    test_level()
    ps=data();items=list(ps)
    allrows=[];specs=[]
    for name,k in budget_options().items():
        z=burn(list(ps.values()),k)
        z['case']=items;z['model']=name
        specs.append(dict(name=name,**asdict(k)))
        allrows.append(z)
        print(name,z.err_kg.max().round(4),flush=True)
    rows=pd.concat(allrows,ignore_index=True)
    rows.to_csv(ROOT/'fuel_routes.csv',index=False,float_format='%.6f')
    pd.DataFrame(specs).to_csv(ROOT/'fuel_specs.csv',index=False)
    a=rows.pivot(index='case',columns='model',values='eq_min')
    print(a[['table','standard','mach2','local_speed','via_range','grid']].round(1).to_string())
if __name__=='__main__':main()
