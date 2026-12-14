"""Joint bearing and arrival-time comparison. Do not interpret counts as event probabilities."""
from arrival import *
def match():
    a=pd.read_csv(ROOT.parent/'phase8/continuations.csv.gz')
    assert len(a)==16200
    q=published().query('source=="Table1"').copy()
    # At a given location the predicted arrival is T2 + modelled time to surface + path/c.
    a['direction'],a['metres']=bearing(a.lon.values,-a.south.values)
    summary=[];closest=[]
    modes={'fixed1486':(1486,1486),'fixed1500':(1500,1500),'near':(1486,1500),'veryWide':(1430,1570)}
    for name,d in a.groupby('site'):
        x=d.source_x.iloc[0];y=-d.source_s.iloc[0]
        heading,dist=bearing(x,y)
        for h in q.itertuples():
            lateral=abs(d.direction-h.bearing)
            znear,s,lon=cross(h.bearing)
            xerr=GEOD.inv(x,y,lon,-s)[2]/1000 if np.isfinite(lon) else np.nan
            for k,(slow,fast) in modes.items():
                lo=T2+d.seconds2+d.metres/fast
                hi=T2+d.seconds2+d.metres/slow
                dt=(lo-h.t).clip(lower=0.)+(h.t-hi).clip(lower=0.)
                ok=(lateral<=1.)
                ok3=(lateral<=3.)
                row=dict(site=name,tag=h.tag,mode=k,bearing=h.bearing,central_angle=heading,
                    central_shift=h.bearing-heading,cross_distance_km=xerr,
                    min_dt=dt.min(),under1=ok.sum(),min_dt_1=dt[ok].min(),under3=ok3.sum(),min_dt_3=dt[ok3].min(),
                    n1_5=(ok&(dt<=5.)).sum(),n3_5=(ok3&(dt<=5.)).sum(),n3_30=(ok3&(dt<=30.)).sum())
                summary.append(row)
                if ok3.any():
                    i=dt[ok3].idxmin()
                    closest.append(dict(site=name,tag=h.tag,mode=k,i=i,case=d.loc[i,'case'],elapsed=T2-T0+d.seconds2.loc[i],
                        lon=d.lon.loc[i],south=d.south.loc[i],pred_dir=d.direction.loc[i],az=h.bearing,
                        early=lo.loc[i],late=hi.loc[i],delay_low=h.t-hi.loc[i],delay_high=h.t-lo.loc[i],seconds=dt[i]))
    y=pd.DataFrame(summary)
    y.to_csv(ROOT/'terminal_tests.csv',index=False,float_format='%.7f')
    f=pd.DataFrame(closest)
    f.to_csv(ROOT/'terminal_examples.csv',index=False,float_format='%.7f')
    print(y.groupby('mode')[['n1_5','n3_5','n3_30']].sum())
    print(y.query('mode=="near" and under3>0')[['site','tag','central_shift','cross_distance_km','min_dt_1','min_dt_3']].round(2).to_string(index=False))
    # Count candidate signal *pairs* that can match at least one continuation; randomize which time goes with which bearing.
    times=q.t.values
    rng=np.random.default_rng(241208)
    ix=np.arange(len(q))
    perm=np.argsort(rng.random((50000,len(q))),axis=1)
    aux=[]
    for k,(slow,fast) in modes.items():
        lo=T2+a.seconds2+a.metres/fast
        hi=T2+a.seconds2+a.metres/slow
        for tol in [1.,3.]:
            for clock in [5.,30.]:
                hit=np.zeros((len(q),len(q)),bool)
                for i,ang in enumerate(q.bearing):
                    sel=(a.direction-ang).abs()<=tol
                    if not sel.any():continue
                    hit[i]=((lo[sel].values[:,None]<=times+clock)&(hi[sel].values[:,None]>=times-clock)).any(0)
                count=hit[ix,perm].sum(1)
                aux.append(dict(metric='continuations',label=k,start=0,end=0,tol=tol,clock=clock,observed=hit.trace(),
                             shuffled_mean=count.mean(),shuffled_any=(count>0).mean(),shuffled_ge=(count>=hit.trace()).mean(),n=len(count)))
    for ft,c in product(FTS,[1486.,1500.]):
        distance,s,x=cross(q.bearing.values,ft)
        t=times[None,:]-distance[:,None]/c-T0
        for start,end in [(-5.,5.),(0.,60.),(0.,180.),(0.,360.),(0.,600.)]:
            allowed=(s>=20.)&(s<=41.)
            hit=(t>=start)&(t<=end)&allowed[:,None]
            count=hit[ix,perm].sum(1)
            aux.append(dict(metric='fixedArc',label=f'{ft}_{int(c)}',start=start,end=end,tol=0.,clock=0.,observed=hit.trace(),
                             shuffled_mean=count.mean(),shuffled_any=(count>0).mean(),shuffled_ge=(count>=hit.trace()).mean(),n=len(count)))
    out=pd.DataFrame(aux)
    out.to_csv(ROOT/'shuffles.csv',index=False,float_format='%.7f')
    print(out.query('label=="20000_1486" or (label=="near" and clock==5)').round(3).to_string(index=False))
if __name__=='__main__':match()
