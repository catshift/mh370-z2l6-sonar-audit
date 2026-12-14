"""Replay the reported examples at small steps. Test stored inputs after CSV rounding."""
from bridge import *
def checkmode(mode):
    a=pd.read_csv(HOME/f'bridge_{mode}.csv.gz')
    n=len(a)
    a=a[a.best.notna()].reset_index(drop=True)
    x=a.x.to_numpy()
    p=a[KEYS].copy();p['scenario']=p.scenario.map(EXAMPLES.index)
    q,t,lo,s=prop(x,a.s.to_numpy(),p.to_numpy(float))
    co.check(q)
    loc=pd.read_csv(HOME/'points.csv').set_index('id').loc[a.id]
    dist=G.inv(lo,-s,loc.lon,-loc.south)[2]
    assert abs(t-a.time).max()<.001 and max(dist)<.02
    def back(n):
        acc=[]
        for (da,dur),r in a.groupby(['angle','dur']):
            x,y,b=reverse_leg(r.x.to_numpy(),-r.s.to_numpy(),r.b.to_numpy(),r.kt.to_numpy(),r.v0.to_numpy(),da,n,dur)
            rt,rf=links(x,y,b,r.v0.to_numpy(),r.h0.to_numpy())
            acc.append(pd.DataFrame(dict(lon=x,lat=y,b=b%360.,rt=rt,rf=rf),index=r.index))
        return pd.concat(acc).sort_index()
    g=back(6)
    assert G.inv(a.lon11,a.lat11,g.lon,g.lat)[2].max()<.01
    assert (abs(g.rt-a.res_t).max()<1e-4 and abs(g.rf-a.res_f).max()<1e-4)
    hi=back(120)
    d=G.inv(hi.lon,hi.lat,a.lon11,a.lat11)[2]
    m=np.maximum.reduce([maskcalc(None,q),abs(hi.rt)/29.,abs(hi.rf)/7.])
    # Independently recompute travel from early point to first burst using forward integration.
    def forward(n):
        ends=[]
        for (da,dur),r in a.groupby(['angle','dur']):
            x,y,b=G.fwd(r.lon11,r.lat11,r.az,r.v0*co.KTS*(GAP-dur))
            for j in range(n):
                v=r.v0.to_numpy()+(r.kt-r.v0).to_numpy()*(j+.5)/n
                x,y,b=G.fwd(x,y,b+180.+da/(2*n),v*co.KTS*(dur/n))
                b+=da/(2*n)
            ends.extend(G.inv(x,y,r.x,-r.s)[2])
        return max(ends)
    cl=forward(6)
    assert cl<.01
    return dict(mode=mode,total=n,with_example=len(a),max_impact_m=max(dist),max_forward_m=cl,
        max_shift_m=max(d),max_t_us=abs(hi.rt-a.res_t).max(),max_f_hz=abs(hi.rf-a.res_f).max(),
        max_score_change=abs(a.best-m).max(),at1=int((a.best<=1.).sum()),lost1=int(((a.best<=1)&(m>1)).sum()),
        gained1=int(((a.best>1)&(m<=1)).sum()),lost2=int(((a.best<=2)&(m>2)).sum()))
if __name__=='__main__':
    result=pd.DataFrame([checkmode(mode) for mode in ['direct','bend','finebend','slowbend']])
    print(result.round(6).to_string(index=False))
    result.to_csv(HOME/'bridge_check.csv',index=False,float_format='%.9f',lineterminator='\n')
