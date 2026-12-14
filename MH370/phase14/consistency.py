"""Leave-one-row-out audit of clock zero in Table 1, using only printed observations.
Not a re-determination of the bearing or time of any waveform.
"""
from arrival import *
def main():
    tab=pd.read_csv(ROOT/'arc_tests.csv.gz')
    q=tab.query('source=="Table1" and reported_min==reported_min and c==1500 and angle_shift==0')
    assert q.tag.nunique()==18
    # The reference time implied by a row y is t_obs - range/c - reported_delay.
    # Offset relative to the aircraft's logon. Test an uncalibrated clock and
    # let all other rows vote for a common offset. Do not discard outlier rows.
    res=[];profile=[]
    for (ft,x,y),d in q.groupby(['ft','lon_shift','lat_shift']):
        d=d.sort_values('bearing').reset_index(drop=True)
        speed=np.arange(1430.,1571.)
        err=(d.t-60*d.reported_min-T0).values[:,None]-1000*d.range_km.values[:,None]/speed
        for i,p in enumerate(d.itertuples()):
            ref=np.delete(err,i,axis=0)
            bias=np.median(ref,axis=0)
            mad=np.median(np.abs(ref-bias),axis=0)
            e=err[i]-bias
            for key,j in [('1500',70),('1486',56),('robust',np.argmin(mad))]:
                res.append(dict(tag=p.tag,deg=p.bearing,t=p.t,key=key,ft=ft,dx=x,dy=y,
                     c=speed[j],unadjusted=err[i,j],clock=bias[j],mad=mad[j],error=e[j],
                     corrected_min=p.reported_min+e[j]/60.))
            if p.tag=='k3902_26824':
                for j,u in enumerate(speed):
                    profile.append(dict(ft=ft,dx=x,dy=y,c=u,mad=mad[j],clock=bias[j],error=e[j]))
    a=pd.DataFrame(res)
    a.to_csv(ROOT/'jackknife.csv',index=False,float_format='%.6f')
    b=pd.DataFrame(profile)
    b.to_csv(ROOT/'jackknife_speed.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    m=a.query("key=='1500' and ft==20000 and dx==0 and dy==0").copy()
    print(m[['tag','clock','mad','error','corrected_min']].round(2).to_string(index=False))
    print(a.query("tag=='k3902_26824'").groupby('key').error.agg(['min','median','max']).round(2))
    print(b.error.min(),b.error.max())
    assert b.error.max() < -30.
if __name__=='__main__':main()
