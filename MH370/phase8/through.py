"""Hold the turn midpoint fixed. Check C1 record shape after fitting its mean, not every SU as independent."""
from joint_checks import *
def main():
    rows=[]
    t0=time.time()
    for key in ('across','across_adjust','across_shift'):
        spec=menu().get(key,North(phase='during',side=30.))
        for duration in [100.,130.,175.]:
            for t in np.unique(np.r_[2395.-duration/2,np.arange(2350.,2511.,10.),TC,2456.354+duration/2]):
                if t<2395.-duration/2 or t>2500.5+duration/2:continue
                n=replace(spec,lock=t,dur=duration)
                q=joint([32.,35.,38.],n,['geodesic','track','heading'],2,iterations=20,free_lat=True)
                for _,v in best(q).head(1).iterrows():
                    _,info,calls=forward(v,n,step=3.)
                    m=info['mean_c1']
                    rows.append(dict(case=key,seconds=t,utc=utc(t),duration=duration,
                        overlap=max(0.,min(t+duration/2,2456.354)-max(2395.354,t-duration/2)),
                        south=v.south,lon=v.lon,mode=v['mode'],score=v.score,
                        c1=v.call1,bank=v.bank,az=v.az,bfo_t=v.T_hz,delay_t=v.T_time,
                        score_full=v.score+(m*m-v.call1*v.call1)/(n.c1**2),**info))
            print(key,duration,len(rows),round(time.time()-t0,1),flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'through.csv',index=False,float_format='%.7f')
    z=a[a.duration==130.]
    print(z[z['case']=='across_adjust'][['utc','overlap','score_full','c1','mean_c1','spread_c1','range_c1','bank']].round(2).to_string(index=False))
if __name__=='__main__':main()
