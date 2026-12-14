"""Forward replay from the inferred 18:02 state, conditional on turn controls estimated in reverse."""
from early_grid import *
def names():
    return [key+'_'+form for key in PRIMARY for form in ['fixed','ramp','bend']]+[
            key+'_ramp' for key in ['later','fall','late_mix','slow','first_out','first_later','shift_plusT',
              'X_FL400_adjust','X_NCEP_adjust','S_NCEP','mix_adjust']]
def replay(q,e,step=2.,dt=20.,tadd=()):
    mech=e.n
    v=q.get('k_initial',q.kt) if e.shape in ['ramp','bend'] else q.kt
    bdelta=q.get('b_delta',0.) if e.shape=='bend' else 0.
    duration=min(T0-e.time,e.change or (T0-e.time))
    a=mech.fl0
    heading=q.b02
    t=np.unique(np.r_[np.arange(e.time,T0,dt),T0-duration,T0])
    t=t[t>=e.time-1.e-7]
    t[0]=e.time
    l=[]
    r=e.time
    for end in t:
        f=lambda s:np.clip(1.+(s-T0)/duration,0.,1.)
        lo=f(r);hi=f(end)
        l.append(leg(end,heading if not l else 999.,-(v+(q.kt-v)*lo),a,'geodesic' if e.geo else 'track',
                     turn=-bdelta*(hi-lo),speed2=-(v+(q.kt-v)*hi),**mech.c.conditions()))
        r=end
    z=toframe(run(e.time,q.x02,q.y02,l,step=step,jobs=1)[0])
    z['seconds']=t;z['utc']=[utc(i) for i in t];z['fl']=a
    w=q.copy();w['xR']=z.lon.iloc[-1];w['yR']=z.lat.iloc[-1]
    samples=np.r_[np.arange(T0,TS[-1],dt),tadd]
    south,checks,calls=forward(w,mech,step=step,sample=samples)
    checks['error22']=GEOD.inv(q.xR,q.yR,w.xR,w.yR)[2]
    checks['to19']=float(nm((q.lon,-q.south),(south.lon.iloc[-1],south.lat.iloc[-1]))*1852.)
    checks['max_mach']=max(z.mach.max(),checks['max_mach'])
    for k in ['air_dist','ground_dist']:south[k]+=z[k].iloc[-1]
    path=pd.concat([z.iloc[:-1],south],ignore_index=True)
    assert path.seconds.is_monotonic_increasing and path.seconds.is_unique
    checks['minimum_step']=min(np.diff(path.seconds))
    return path,checks,calls
def main():
    spec=tests()
    a=pd.read_csv(ROOT/'early_best.csv').set_index('case')
    rows=[];tracks=[];calls=[]
    for name in names():
        q=a.loc[name].copy();e=spec[name]
        path,info,phone=replay(q,e,tadd=[22530.])
        path['case']=name;info['case']=name;phone['case']=name
        rows.append(info);tracks.append(path);calls.append(phone)
    b=pd.DataFrame(rows)
    print(b[['case','max_error','error22','end_error','to19','max_mach','mean_c1','mean_c2']].round(3).to_string(index=False))
    assert b.error22.max()<10 and b.to19.max()<100. and b.flag.max()==0
    b.to_csv(ROOT/'early_replay.csv',index=False,float_format='%.7f')
    pd.concat(tracks).to_csv(ROOT/'early_tracks.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    pd.concat(calls).to_csv(ROOT/'early_calls.csv',index=False,float_format='%.7f')
if __name__=='__main__':main()
