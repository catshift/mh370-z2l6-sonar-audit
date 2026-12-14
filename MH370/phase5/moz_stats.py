"""Model-dependence, source bands, early arrivals and paired endpoint persistence."""
from africa import *
def band(s):
    return np.select([s<=32,s<=36],['26-32','33-36'],'37-40')
def run():
    a=pd.read_csv(HOME/'africa.csv',dtype={'variant':str})
    f=pd.read_csv(HOME/'moz_crossings.csv.gz',dtype={'variant':str})
    q=pd.read_csv(HOME/'moz_replay.csv',dtype={'variant':str})
    assert len(a)==180 and a.n.sum()==18_000_000 and (q.error==0).all()
    for t in [a,f,q]:t['band']=band(t.south)
    use=f[f.distance_km<=25]
    assert (use.route==use.last_route).all()
    assert not use.lat_47p25.between(-24.63,-12.53).any()
    data=[]
    for site in DEADLINES:
        for key,v in a.groupby('variant',sort=False):
            for region,w in list(v.groupby('band'))+[('all',v)]:
                t=use[(use.site==site)&(use['variant']==key)&(use.south.isin(w.south))]
                assert w[site+'_25_0'].sum()==len(t)
                row=dict(site=site,variant=key,band=region,n=w.n.sum(),land=len(t),per_million=len(t)*1e6/w.n.sum(),
                    north=(t.route=='N').sum(),early=(t.lag>90).sum(),lag_median=t.lag.median(),after90=(t.lag<=90).sum(),
                    after30=(t.lag<=30).sum(),repeated=(t.west_passes_47p25>1).sum(),
                    south_median=t[t.route=='S'].lat_47p25.median(),north_median=t[t.route=='N'].lat_47p25.median(),
                    min_lag=t.lag.min(),max_lag=t.lag.max())
                for r in [15,50,100,250]:row['hit'+str(r)]=w[f'{site}_{r}_0'].sum()
                for k in ['af_20150701','af_20151001','af_20151201','af_20151228','au_20151228','exit_20151228','mad_20151228','moz_20151228']:
                    row[k]=w[k].sum()
                data.append(row)
    d=pd.DataFrame(data)
    d.to_csv(HOME/'moz_bands.csv',index=False,float_format='%.7f')
    route=use.groupby(['site','variant','route']).agg(n=('index','size'),passage=('day_47p25','median'),
         passed_lat=('lat_47p25','median'),arrival=('day','median'),lag=('lag','median'),
         lag_q10=('lag',lambda s:s.quantile(.1)),lag_q90=('lag',lambda s:s.quantile(.9)),
         last_passage=('last_day_47p25','median'),last_lat=('last_lat_47p25','median'),repeats=('west_passes_47p25',lambda s:(s>1).sum()))
    route.to_csv(HOME/'moz_passage.csv',float_format='%.5f')
    paired=[]
    for site,z in q.groupby('site'):
        for reg,g in list(z.groupby('band'))+[('all',z)]:
            for var,t in list(g.groupby('variant'))+[('all',g)]:
                ref=t[t.forcing=='coarse'].sum(numeric_only=True)
                for forcing,h in t.groupby('forcing'):
                    v=h.sum(numeric_only=True)
                    for k in ['15','25','25_30','50','100']:
                        assert v['orig'+k]==ref['hit'+k]
                        aa=ref['hit'+k];bb=v['hit'+k];both=v['shared'+k]
                        lost=v['leave'+k];gain=v['enter'+k]
                        assert aa>=lost+both and bb>=gain+both
                        total=aa+bb-both-lost-gain
                        paired.append(dict(site=site,band=reg,variant=var,forcing=forcing,metric=k,n=int(v.n),
                            original=int(aa),modified=int(bb),same=int(both),leave=int(lost),enter=int(gain),
                            common=int(v.both_in),overlap=both/total if total else np.nan,
                            common_endpoint_km=v.endpoint_sum/v.both_in))
    p=pd.DataFrame(paired)
    p.to_csv(HOME/'moz_stability.csv',index=False,float_format='%.6g')
    base=d[(d.site=='daghatane')&(d.band=='all')]
    print(base[['variant','land','north','lag_median','after90','af_20150701','af_20151228','au_20151228','exit_20151228']].round(1).to_string(index=False))
    print(p.query("band=='all' and variant=='all' and forcing=='fine' and metric in ['25','25_30']").round(4).to_string(index=False))
    print(d[d.band!='all'].groupby(['site','band'])[['n','land','hit50','hit100','after30','after90']].sum())
if __name__=='__main__':run()
