"""Integrate schedules with no free cruise Mach. Fixed or reselected true track. UTC."""
from lrc import *
from dataclasses import replace
TURN=11400.
ASCENTS=[6960.,12300.,17400.]
def jobs():
    for fl in np.arange(300.,391.,10):
        k=Rule(fl0=fl,fl1=fl)
        yield 'standard',k
        yield 'weather',replace(k,warm=.003)
        yield 'weather_lean',replace(k,warm=.003,factor=.98)
        yield 'weather_rich',replace(k,warm=.003,factor=1.02)
        yield 'low',replace(k,warm=.003,kg=-1000.)
        yield 'high',replace(k,warm=.003,kg=1000.)
        yield 'southern_peak',replace(k,pin='south',warm=.003)
        yield 'slower',replace(k,accel=-.010,warm=.003)
        yield 'faster',replace(k,accel=.010,warm=.003)
        if fl+20<=390:
            for i in ASCENTS:
                for change in [20.,40.]:
                    if fl+change>390:continue
                    yield 'step',replace(k,pivot=i,warm=.003,fl1=fl+change)
def grid(dense=False):
    rows=[];raw={}
    for j,(label,c) in enumerate(jobs()):
        for d,tt,h,m,w,start,x0,y0 in schedule(c,dense):
            # No change in velocity law before the actual late exhaustion event is claimed.
            k=len(rows)
            rows.append(dict(key=k,case=j,kind=label,**asdict(c),**d,t=start,x=x0,y=y0))
            raw[k]=(tt,h,m,w)
    a=pd.DataFrame(rows)
    return a,raw
def integrate(q,c,u,mode='track',dense=False,record=False):
    ts=np.unique(np.r_[TT,TARGET,np.arange(U+60,TT[-1],120. if dense else 420.),TURN-45,TURN+45,ASCENTS,np.array(ASCENTS)+600.])
    start=q.t.to_numpy()
    assert ts[0]>start.max()
    h,m,w=[np.array([np.interp(np.r_[a.t,ts],c[a.key][0],c[a.key][col]) for a in q.itertuples()]) for col in range(1,4)]
    idx=np.arange(len(q))
    it=np.searchsorted(ts,TT)
    def travel(i,z,detail=False):
        ang=z[:,0];k=0. if z.shape[1]<2 else z[:,1]
        legs=[]
        for j,t in enumerate(ts):
            turn=k if t==TURN+45 else 0.
            legs.append(pr.leg(t,ang if j==0 else 999.,m[i,j],h[i,j],mode,turn=turn,speed2=m[i,j+1],fl2=h[i,j+1]))
        tr=pr.run(start[i],q.x.to_numpy()[i],q.y.to_numpy()[i],legs,30. if dense else 80.,jobs=6,validate=False)
        z=tr[:,it]
        alt=z[:,:,9].copy();alt[:,-1]=6.096
        dt,bf=n.link(TT,z[:,:,0],z[:,:,1],alt,z[:,:,3],z[:,:,4],state=n.SS)
        t0=dt-n.BT;f0=bf-n.BF
        return (tr,z,t0,f0) if detail else losses(Trial(fit='all'),t0,f0)
    if u=='186':p=np.full((len(q),1),186.)
    elif u=='fit':
        p=optimize(travel,np.full((len(q),1),186.),[(180.,190.)],[.001],15)[0]
    elif u=='change':
        p=optimize(travel,np.tile([185.,-4.],(len(q),1)),[(180.,190.),(-12.,12.)],[.001,.001],22)[0]
    else:raise ValueError(u)
    tr,z,dt,df=travel(idx,p,True)
    assert not tr[:,-1,15].any()
    residual=losses(Trial(fit='all'),dt,df)
    # When optimizing the turn the speed sequence is unchanged, so any small temperature effect on
    # mass relative to the 186° reference is diagnostic only; do not feed it back into the signal fit.
    hmean=(h[:,1:]+h[:,:-1])*.5
    theta=tr[:,:,12]-temp(h[:,1:])
    duration=np.diff(np.column_stack([start,np.broadcast_to(ts,(len(q),len(ts)))]),axis=1)
    active=(ts<TARGET)
    data=dict(motion=u,angle=p[:,0],turn=p[:,1] if p.shape[1]>1 else 0.,
        score=sq(residual),bto_score=sq(residual[:,:6]),bfo_score=sq(residual[:,6:]),south=-z[:,-1,1],lon=z[:,-1,0],
        dt19=dt[:,6],df2314=df[:,4],rms5=sq(dt[:,EARLY])**.5/np.sqrt(5),
        av_temp=(theta[:,active]*duration[:,active]).sum(1)/duration[:,active].sum(1),
        km_air=z[:,-1,14])
    for j in EARLY:data['dt'+E[j]]=dt[:,j]
    f=q.assign(**data)
    if record:
        return f,ts,h,m,w,tr
    return f
def main():
    t=time.monotonic()
    rows=[]
    for dense in [False,True]:
        q,c=grid(dense)
        print('inputs',dense,len(q),time.monotonic()-t,flush=True)
        df=pd.concat([integrate(q,c,u,dense=dense) for u in ['186','fit','change']],ignore_index=True)
        if not dense:
            coarse=df.copy()
            continue
        df['delta_s']=df.south-coarse.south
        df['delta_sc']=df.score-coarse.score
    print('numerical check',df[['delta_s','delta_sc']].abs().quantile([.5,.95,1.]))
    out(df,'results.csv.gz')
    b=df.sort_values('score').drop_duplicates(['kind','model','motion'])
    out(b,'preferred.csv')
    a=b.query("model=='timed' and kind in ['weather','standard','step','slower','faster']")
    print(a[['kind','motion','fl0','fl1','pivot','scale','first','last','angle','turn','south','lon','score','rms5','dt19']].round(3).to_string(index=False))
    print('elapsed',round(time.monotonic()-t,1))
if __name__=='__main__':main()
