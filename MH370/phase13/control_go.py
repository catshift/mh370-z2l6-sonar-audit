"""Transfer the prepared intensity profile and local peak test to Go Phoenix."""
from pitch import *
S_GO=32.75+np.arange(8000)*.0003
R_GO=np.arange(-12*1852,15*1852,5.)
def test_go():
    q=pd.read_csv(ROOT/'pairs.csv').query("pair_source=='Go'").copy()
    assert len(q)==76
    d=q.query("600<=separation<=850").copy()
    assert len(d)==31
    sector=np.floor((d.s-32.75)/.30).astype(int)
    z=section(S_GO,R_GO,['Go'],'go')['Go']
    allowed=(abs(S_GO[:,None]-q.s.values[None,:])>.009).all(1)
    print(len(S_GO),allowed.sum(),flush=True)
    rows=[];records=[];sp=[]
    for j in [-1]+list(range(8)):
        keep=allowed if j==-1 else allowed&(np.arange(len(S_GO))//1000==j)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            p=profiles(z,keep,R_GO)
        v=p.resid.values.copy()
        v[p.n<70]=np.nan
        t=contrast(v)
        peaks=find_peaks(t,distance=160,height=7,prominence=7)[0]
        print(j,int(keep.sum()),len(peaks),flush=True)
        lag=acf(t)
        pk=find_peaks(lag.ac.values,distance=30)[0]
        lag['sector']=j;lag['rank']=np.nan
        lag.loc[pk,'rank']=lag.loc[pk].ac.rank(ascending=False)
        sp.append(lag)
        p['score']=t;p['sector']=j;p['n_all']=int(keep.sum())
        p['peak']=np.isin(np.arange(len(p)),peaks)
        records.append(p)
        for v in (d if j==-1 else d[sector==j]).itertuples():
            for shift in range(-800,801,100):
                mid=v.r*1852.+shift
                peak=R_GO[peaks[np.argmin(abs(R_GO[peaks]-mid))]] if len(peaks) else np.nan
                height=np.interp(mid,R_GO,t,left=np.nan,right=np.nan)
                rows.append(dict(sector=j,lo=v.lo,hi=v.hi,s=v.s,minimum=v.min_rad,separation=v.separation,
                      shift=shift,mid=mid,score=height,peak=peak,off=mid-peak,
                      distance=abs(mid-peak) if np.isfinite(height) else np.nan))
    pd.concat(records).to_csv(ROOT/'go_profiles.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    pd.concat(sp).to_csv(ROOT/'go_lags.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    w=pd.DataFrame(rows)
    assert len(w)==31*2*17
    w.to_csv(ROOT/'go_test.csv',index=False,float_format='%.7f')
    out=[]
    for k in ['all','local']:
        for floor in [0,25,50]:
            for shift in range(-800,801,100):
                b=w[(w.minimum>=floor)&(w['shift']==shift)&((w.sector<0)==(k=='all'))]
                out.append(dict(scope=k,radius=floor,shift=shift,n=len(b),valid=b.distance.notna().sum(),
                   n50=(b.distance<=50).sum(),n100=(b.distance<=100).sum(),n200=(b.distance<=200).sum(),
                   median=b.distance.median()))
    a=pd.DataFrame(out)
    a.to_csv(ROOT/'go_control.csv',index=False,float_format='%.5f')
    print(a.query('shift==0').round(2).to_string(index=False))
    print(w.query("lo=='B0047' and shift==0").round(2).to_string(index=False))
if __name__=='__main__':test_go()
