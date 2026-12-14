"""Independent dense integration of the phase30 controls and table-anchored fuel comparisons."""
from join import *
import fuel_run as fuel
def replay(r,c,anchor,step=10.):
    t,x,y,h=anchor
    fl=c.climb or h
    finish=r.end_t;start=finish-c.dur
    mc=r.mach;az=r.angle
    g=pr.run(t,x,y,[pr.leg(n.TRISE,az,mc,h,fl2=fl),pr.leg(finish,az,mc,fl)],5.,jobs=1)[0,-1,7]/K
    # Include every event time exactly. Sampling of the 18:40 phone window is sub-second where observations exist.
    dates=np.unique(np.r_[np.arange(n.TP,t,step),start,finish,n.TRISE,CALL.seconds.to_numpy(),t,np.linspace(start,finish,57)])[::-1]
    assert dates[-1]==n.TP
    def command(a):
        if a>finish:
            m=fl+(h-fl)*np.clip((a-n.TRISE)/(t-n.TRISE),0.,1.)
            return az,mc,m
        v=np.clip((a-start)/c.dur,0.,1.)
        u=smooth(v)
        w=u+c.skew*u*(1.-u)
        return r.north_deg+(az-r.north_deg)*w,-r.north_kt+(r.north_kt-g)*v,fl
    prev=t;legs=[]
    for a in dates:
        b0,u,v=command(prev)
        b1,w,z=command(a)
        if prev>finish and a==finish:w=mc
        legs.append(pr.leg(a,b0,u,v,turn=b1-b0,speed2=w,fl2=z))
        prev=a
    back=pr.toframe(pr.run(t,x,y,legs,2.,jobs=1)[0][::-1])
    back['seconds']=dates[::-1]
    back['fl']=[command(a)[2] for a in dates[::-1]]
    post=np.unique(np.r_[t,TT,np.arange(t,TT[-1],45.),SPEED_END,
        ([c.pivot-45.,c.pivot,c.pivot+45.] if c.pivot else [])])
    def course(a):return az+(r.turn*np.clip((a-c.pivot+45.)/90.,0.,1.) if c.pivot else 0.)
    l=[pr.leg(b,course(a),mc,h,turn=course(b)-course(a)) for a,b in zip(post,post[1:])]
    after=pr.toframe(pr.run(t,x,y,l,10.,jobs=1)[0])
    after['seconds']=post[1:];after['fl']=h
    # Two records share one epoch. Keep both recorded values.
    w=back.set_index('seconds',drop=False).loc[CALL.seconds.to_numpy()]
    assert len(w)==51 and np.allclose(w.seconds,CALL.seconds)
    tt=w.seconds.to_numpy()
    _,bf=n.link(tt,*[w[k].to_numpy() for k in ['lon','lat','km','u','v']])
    cf=bf-CALL.bfo.to_numpy()
    delta=km(back.iloc[0][['lon','lat']].to_numpy(),[r.x28,r.y28])
    last=km(after.iloc[-1][['lon','lat']].to_numpy(),[r.lon,-r.south])
    q=pd.concat([back,after],ignore_index=True)
    hd=np.unwrap(q.heading.to_numpy()*RAD)
    omega=np.diff(hd)/np.diff(q.seconds)
    bank=np.arctan(abs(omega)*(q.tas.to_numpy()[1:]+q.tas.to_numpy()[:-1])*.5/9.80665)/RAD
    rec=dict(component=r.component,scenario=r.scenario,fl=r.fl,south=r.south,lon=r.lon,score=r.score,
       call_fit=r.call1,call_dense=cf.mean(),late_minus_initial=bf[40:].mean()-bf[:40].mean(),call_span=np.ptp(bf),
       shape_rms=cf.std(),bank_hint=r.b_turn,bank_dense=bank.max(),diff28=delta,diff19=last,
       max_mach=q.mach.max(),min_mach=q.mach.min(),dt19=r.last,bias2=r.call2)
    return q,rec
def main():
    a=pd.read_csv(ROOT30/'best.csv')
    anchors=points().set_index(['component','fl'],drop=False)
    d=dict(trials())
    paths=[];history=[];info=[]
    for r in a[a.component.isin([0,126,161])].itertuples():
        row=anchors.loc[(r.component,r.fl)]
        p,rec=replay(r,d[r.scenario],row[['t','x','y','fl']].to_numpy())
        paths.append(p)
        info.append(rec)
        if r.scenario in ['flex','chart','2110','2110_climb','no_offset','186']:
            history.append(p.assign(component=r.component,scenario=r.scenario))
    b=pd.DataFrame(info)
    store(pd.concat(history,ignore_index=True),'tracks.csv.gz')
    store(b,'dense.csv')
    print('max position diff km',b.diff28.max(),b.diff19.max(),'phone',abs(b.call_fit-b.call_dense).max(),flush=True)
    out=[]
    choices=['standard','table','no_temp','no_turn','curve','via_range','lean','rich','grid']
    for method in choices:
        w=fuel.burn(paths,fuel.budget_options()[method])
        out.append(pd.concat([b,w.add_prefix('fuel_')],axis=1).assign(method=method))
    z=pd.concat(out,ignore_index=True)
    store(z,'fuel.csv.gz')
    f=z.pivot(index=['component','scenario'],columns='method',values='fuel_eq_min').reset_index()
    u=b.merge(f,on=['component','scenario'],validate='one_to_one')
    v=z[z.method=='standard'][['component','scenario','fuel_required','fuel_surplus','fuel_gap','fuel_outside','fuel_err_kg']]
    u=u.merge(v,on=['component','scenario'],validate='one_to_one')
    store(u,'budget.csv')
    print(u.query("component==0 and scenario in ['flex','chart','2110','2110_climb','186','no_offset','climb','2110_chart']")[
          'scenario fl south score call_dense call_span bank_dense standard table no_temp lean rich fuel_surplus fuel_gap fuel_outside'.split()].round(3).to_string(index=False))
if __name__=='__main__':main()
