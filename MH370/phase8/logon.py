"""Secondary R/T calibration and radial rate audit with no assumption about the aircraft's position."""
from acars import *
def offset():
    s=pd.read_csv(ROOT/'rt_groups.csv')
    ans=[]
    for method in ['velocity','chord']:
        for gap in [.5,2.]:
            q=s[(s.source=='figure')&(s.method==method)&(s.gap==gap)]
            r=q[q.channel=='R1200'].set_index('window');t=q[q.channel=='T1200'].set_index('window')
            d=t.bias-r.bias;f=t.freq-r.freq
            for name,idx in [('all',d.index),('ground',d.index[:3]),('flying',d.index[3:]),('last',d.index[-2:])]:
                a=d.loc[idx];b=f.loc[idx].dropna()
                ans.append(dict(method=method,gap=gap,selection=name,n=len(a),n_freq=len(b),T_offset=5000-a.mean(),
                    spread_us=a.std(),freq_delta=b.mean(),spread_hz=b.std()))
    p=pd.DataFrame(ans)
    p.to_csv(ROOT/'logon_offsets.csv',index=False,float_format='%.7f')
    return p
def bursts():
    cal=offset().iloc[0]
    q=packets().query('seconds>0 and seconds<2000').copy()
    q['adjusted']=q.adj-np.where(q.channel=='T1200',5000-cal.T_offset,0)-np.where(q.bto==51700,5*7820,0)
    q['corrected_hz']=q.bfo-np.where(q.channel=='T1200',cal.freq_delta,0.)
    q['sigma']=np.select([q.channel=='R600',q.bto==51700,q.channel=='T1200'],[62,43,35],29)
    q['label']=['R600','abnormal','middle','middle','middle','late','T','late']
    q.to_csv(ROOT/'logon.csv',index=False,float_format='%.7f')
    return q.reset_index(drop=True)
def group(q,selection):
    # Labels only. Measurement formulas are evaluated at exact times in the flight fitting code.
    if selection=='book':return q.iloc[[1,5,7]]
    if selection=='ordinary':return q.iloc[[0,2,3,4,5,7]]
    if selection=='standard':return q.iloc[[2,3,4,5,7]]
    if selection=='all':return q
    if selection in ('cluster','cluster_no_T','cluster_no_A','physical'):
        a=q.groupby('label',sort=False).mean(numeric_only=True).reset_index()
        if selection=='physical':a.loc[a.label=='abnormal','adjusted']+=37.5
        if selection=='cluster_no_T':a=a[a.label!='T']
        if selection=='cluster_no_A':a=a[a.label!='abnormal']
        return a
    raise ValueError(selection)
def rates(q):
    # Linear BTO(t) fit. Remove the local derivative at rest, use the along-track derivative for scale.
    e=pd.read_csv(ROOT/'radar_map.csv').iloc[14]
    t=1630.;az=296.;h=9.144
    x,y,_=GEOD.fwd(e.lon_last,e.lat_last,az,(t-1332.207)*495*KTS)
    x1,y1,_=GEOD.fwd(x,y,az,1000.)
    base=link(t,x,y,h,0.,0.)[0]
    sat_rate=link(t+1,x,y,h,0.,0.)[0]-base
    gradient=link(t,x1,y1,h,0.,0.)[0]-base
    rows=[]
    for name in ['book','ordinary','standard','all','cluster','cluster_no_T','cluster_no_A','physical']:
        u=group(q,name)
        x=u.seconds.to_numpy()-t
        y=u.adjusted.to_numpy();sig=u.sigma.to_numpy(float)
        X=np.column_stack([np.ones(len(u)),x])
        A=X/sig[:,None]
        b=np.linalg.lstsq(A,y/sig,rcond=None)[0]
        se=np.sqrt(np.linalg.inv(A.T@A)[1,1])
        v=495.
        slope=gradient*v*KTS/1000+sat_rate
        b0=np.average(y-x*slope,weights=sig**-2)
        score=np.sum(((X@b-y)/sig)**2)
        rows.append(dict(model=name,measurements=len(y),offset=b[0],slope=b[1],se=se,kt=(b[1]-sat_rate)/gradient*1.e3/KTS,
                     slope495=slope,diff495=abs(slope-b[1])/se,kt_se=abs(se/gradient)*1.e3/KTS,score=score,
                     score495=np.sum(((y-x*slope-b0)/sig)**2),along495_nm=(b0-base)/gradient/1.852))
    c=pd.DataFrame(rows)
    c.to_csv(ROOT/'logon_rate.csv',index=False,float_format='%.7f')
    return c
if __name__=='__main__':
    a=bursts()
    print(a[['utc','channel','n','adjusted','corrected_hz','sigma','label']].round(3))
    print(rates(a).round(3).to_string(index=False))
