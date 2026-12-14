"""Sensitivity of the public 2023 ensemble to temperature series and an explicit location test."""
from compile_paths import AGES,CACHE,np,pd
from sst import HOME,SST
from dtw import dtw
from scipy.stats import spearmanr
from trackback import d
from scipy.ndimage import maximum_filter1d, minimum_filter1d
from figurecheck import extract
def scores(tag):
    f=pd.read_csv(CACHE/f'DTWscore_from{tag}.csv')
    f.columns=['particle','score']
    a=f.sort_values('particle')
    assert np.array_equal(a.particle.to_numpy(),1+np.arange(50000))
    return a.score.to_numpy()
def get_t():
    f=pd.read_csv(CACHE/'Isotope_day_interpolate.csv')
    g=pd.read_csv(CACHE/'Isotope_day2.csv').dropna()
    assert np.array_equal(f['days2-25'],np.arange(155)) and len(g)==49
    return f.temp.to_numpy(),g['days2-25'].to_numpy(dtype=int),g.temp.to_numpy()
def profile(tag):
    duration=AGES[tag]
    ref,days,t=get_t()
    return np.arange(508-duration,509),np.interp(np.linspace(0,154,duration+1),np.arange(155),ref),np.rint(days*duration/154).astype(int),t
def sample(tag):
    return np.load(CACHE/f'{tag}.npy',mmap_mode='r')
def dist(x,y):
    return d.hav(x.astype('d'),y.astype('d'),55.5,-21.1)
def latlon(X,Y,u):
    return dict(median_east=np.median(X[u]),lon_q10=np.quantile(X[u],.1),lon_q90=np.quantile(X[u],.9),
                median_south=-np.median(Y[u]),south_q10=np.quantile(-Y[u],.1),south_q90=np.quantile(-Y[u],.9))
def ranking(tag,sea):
    X,Y,T=sample(tag)
    t,ref,days,obs=profile(tag)
    final=dist(X[:,-1],Y[:,-1])
    recent=np.min(dist(X[:,-41:],Y[:,-41:]),axis=1)
    ranges={'end50':final<=50,'end150':final<=150,'end220':final<=220,'end300':final<=300,
            'near20_150':recent<=150,'near20_220':recent<=220,'near20_300':recent<=300}
    ok=np.ones(len(T),bool)
    fields={}
    for key,A in [('hycom',T[:,::2]),('noaa',sea(t[None,:],Y[:,::2],X[:,::2]))]:
        ok&=np.isfinite(A).all(axis=1)
        fields[key+'_dtw']=dtw(A,ref,3)
        fields[key+'_rms']=np.sqrt(np.mean((A-ref)**2,axis=1))
        fields[key+'_anchor']=np.sqrt(np.mean((A[:,days]-obs)**2,axis=1))
        fields[key+'_shape']=np.std(A[:,days]-obs,axis=1)
    fields['published_file']=scores(tag)
    f=pd.DataFrame(dict(tag=tag,particle=np.arange(1,len(T)+1),x0=X[:,0],y0=Y[:,0],x1=X[:,-1],y1=Y[:,-1],
                       final=final,recent=recent,common=ok,**fields))
    f.to_csv(CACHE/f'full_{tag}.csv',index=False)
    subset=f.loc[ranges['near20_300']].copy()
    subset.to_csv(HOME/f'near_{tag}.csv.gz',index=False,float_format='%.6f')
    top=[]
    summary=[]
    for method,values in fields.items():
        p=np.argsort(values,kind='stable')
        p=p[np.isfinite(values[p])]
        for rank,i in enumerate(p[:5],1):
            full=dist(X[i],Y[i])
            top.append(dict(tag=tag,method=method,rank=rank,particle=i+1,score=values[i],lon0=X[i,0],lat0=Y[i,0],
                        maxlon=X[i].max(),maxlat=Y[i].max(),lon1=X[i,-1],lat1=Y[i,-1],
                        km=final[i],recent_km=recent[i],closest_km=full.min(),maxkm=full.max()))
        for name,hit in ranges.items():
            kk=np.flatnonzero(hit[p])
            if len(kk)==0:continue
            u=p[kk[:max(1,int(np.ceil(len(kk)*.05)))]]
            vals=dict(tag=tag,method=method,window=name,hit=hit.sum(),finite=len(p),valid_hit=len(kk),
                      first_rank=kk[0]+1,top5=(kk<5).sum(),top50=(kk<50).sum(),top500=(kk<500).sum(),
                      best_id=p[kk[0]]+1,best_score=values[p[kk[0]]],best_lon=X[p[kk[0]],0],best_lat=Y[p[kk[0]],0],
                      best_end_km=final[p[kk[0]]],median_score=np.median(values[p[kk]]),
                      n_top5pct=len(u),**latlon(X[:,0],Y[:,0],u))
            summary.append(vals)
    comparison=[]
    for lab,one,two in [('products','hycom_dtw','noaa_dtw'),('time_weight','hycom_rms','hycom_anchor'),
                        ('time_weight_noaa','noaa_rms','noaa_anchor'),('method','hycom_dtw','hycom_rms'),
                        ('archived','hycom_dtw','published_file'),('daily_shape','hycom_anchor','hycom_shape')]:
        for name,hit in dict(all=np.ones(len(f),bool),end150=ranges['end150'],end220=ranges['end220'],near20_300=ranges['near20_300']).items():
            a,b=fields[one],fields[two]
            valid=hit&np.isfinite(a+b)
            ii=np.flatnonzero(valid)
            na,nb=[ii[np.argsort(v[ii],kind='stable')] for v in (a,b)]
            if len(ii)<5:continue
            N=int(np.ceil(len(ii)*.05))
            comparison.append(dict(tag=tag,pair=lab,window=name,n=len(ii),rho=spearmanr(a[valid],b[valid]).statistic,
                              top5_common=len(set(na[:5])&set(nb[:5])),n_top5pct=N,
                              top5pct_common=len(set(na[:N])&set(nb[:N])),first_a_id=na[0]+1,first_b_id=nb[0]+1,
                              first_position_diff_km=d.hav(float(X[na[0],0]),float(Y[na[0],0]),float(X[nb[0],0]),float(Y[nb[0],0]))))
    return summary,top,comparison
def audit():
    rows=[]
    for tag in AGES:
        X,Y,T=sample(tag)
        start=np.unique(np.c_[X[:,0],Y[:,0]],axis=0)
        period=len(start)
        breaks=(X[period:,0]!=X[:-period,0])|(Y[period:,0]!=Y[:-period,0])
        assert np.sum(breaks)==(135 if tag=='Feb25' else 0)
        for table in AGES:
            a=scores(table)
            z=np.minimum(a,60)
            lag=np.corrcoef(z[period:],z[:-period])[0,1]
            miss=np.isnan(T[:,:128:2]).any(axis=1)
            early=dtw(T[:,:128:2],get_t()[0][:64],3)
            valid=np.isfinite(early+a)
            r=np.corrcoef(early[valid],a[valid])[0,1]
            rows.append(dict(paths=tag,score=table,unique_starts=period,order_exceptions=breaks.sum(),r_lag=lag,r_prefix64=r,ninf=np.isinf(a).sum(),
                             missing_first64=miss.sum(),both=(miss&np.isinf(a)).sum(),mismatches=(miss!=np.isinf(a)).sum()))
    pd.DataFrame(rows).to_csv(HOME/'archive_check.csv',index=False,float_format='%.6f')
    # Optimistic lower bound. For any unnormalised DTW, every retained day has to be matched
    # to at least one permitted reference value. Allow an additional temporal and y-axis tolerance.
    ref=get_t()[0]
    out=[]
    for idx,temp in extract():
        for radius,tol in [(3,0),(4,.10),(5,.20),(7,.3)]:
            high=maximum_filter1d(ref,2*radius+1,mode='nearest')+tol
            low=minimum_filter1d(ref,2*radius+1,mode='nearest')-tol
            gap=np.maximum(0,np.maximum(low-temp,temp-high))
            out.append(dict(id=idx,days_visible=np.isfinite(temp).sum(),radius=radius,tolerance=tol,
                       lower_bound=np.sqrt(np.nansum(gap**2)),archive=scores('Feb25')[idx-1]))
    pd.DataFrame(out).to_csv(HOME/'figure_bounds.csv',index=False,float_format='%.6f')
if __name__=='__main__':
    audit()
    sea=SST()
    stats,tops,compare=[],[],[]
    for tag in AGES:
        a,b,c=ranking(tag,sea)
        stats+=a;tops+=b;compare+=c
        print('ranked',tag,flush=True)
    for out,file in [(stats,'ranking_summary'),(tops,'top_paths'),(compare,'ranking_consistency')]:
        pd.DataFrame(out).to_csv(HOME/f'{file}.csv',index=False,float_format='%.6f')
