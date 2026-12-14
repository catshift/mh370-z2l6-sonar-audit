"""Tabulate paired event and denominator diagnostics. Same seeds shared across models."""
from coastal_exact import *
PRIMARY=['wind010','wind012','stokes']
BANDS=['26-32','33-36','37-40']
def strata(v):
    return pd.cut(v,[25.,32.999,36.999,40.],labels=BANDS)
def io():
    s=pd.read_csv(HOME/'flaps.csv');w=pd.read_csv(HOME/'water.csv')
    assert len(s)==140 and len(w)==420 and (s.n==100000).all()
    assert (s.wet+s.land+s.exit==s.n).all()
    assert not (s[['model','south']].duplicated().any() or w[['site','model','south']].duplicated().any())
    for site in ('kojani','pemba','bernache'):
        d=w[w.site==site].set_index(['model','south']).drop(columns=['site','seed','n'])
        s=s.join(d.add_prefix(site+'_'),on=['model','south'])
    assert s.notna().all().all()
    for tag in ('pemba','bernache'):
        all_=s[tag+'_coast25_0']
        for days in (30,90):assert (s[tag+'_coast25_'+str(days)]<=all_).all()
        assert np.array_equal(s[tag+'_coast25_30'],s[tag+'_land25_30'])
    return s
def band_table(s):
    rows=[]
    keep=[k for k in s if k not in ['model','south','seed','K','capture','grid','dt']]
    for scheme in ('all','integer'):
        df=s if scheme=='all' else s[s.south%1==0]
        for g,models_ in [('primary',PRIMARY),('seven',REGIMES)]+[(k,[k]) for k in REGIMES]:
            v=df[df.model.isin(models_)]
            for band,b in v.groupby(strata(v.south),observed=True):
                row=dict(grid=scheme,drift=g,band=band)
                row.update(b[keep].sum().astype(int).to_dict())
                rows.append(row)
    d=pd.DataFrame(rows)
    d.to_csv(HOME/'flap_bands.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    keys=['aus365','aus508','aus','exit','bernache_censored','pemba_censored']
    for name in ('bernache','pemba','daghatane','paluma','riake','rodrigues'):
        keys.extend([name+'_coast25_'+k for k in ['0','90','30']])
    for name in ('bernache','kojani','pemba'):
        keys.extend([name+'_wet25_'+k for k in ['1','7','30','60']]+[name+'_land25_60'])
    rate=d[['grid','drift','band','n']].copy()
    rate=pd.concat([rate,d[keys].div(d.n,axis=0)*1.e6],axis=1)
    rate.to_csv(HOME/'flap_per_million.csv',index=False,float_format='%.4f')
    return d,rate
def paired():
    result=[];breakdown=[];check=[]
    for site in ['kojani','bernache']:
        q=pd.read_csv(HOME/f'exact_{site}.csv.gz')
        v=pd.read_csv(HOME/f'paired_{site}.csv.gz')
        w=pd.read_csv(HOME/'water.csv').query('site==@site').set_index(['model','south'])
        assert q.shape[0]==v.shape[0]==560
        for scenario in LABELS:
            z=q[q.scenario==scenario].set_index(['model','south']).sort_index()
            old=v[v.scenario==scenario].set_index(['model','south']).sort_index()
            assert np.array_equal(z.n,w.loc[z.index,'regional']) and np.array_equal(z.n,old.n)
            for key in BASE:
                assert np.array_equal(z['origin_'+key],w.loc[z.index,'inside_'+key])
                if scenario=='coarse':assert not z['delta_'+key].any()
                check.append(dict(site=site,scenario=scenario,event=key,n=z.n.sum(),float64=z[key].sum(),float32=old[key].sum(),
                                  overlap64=z['paired_'+key].sum(),overlap32=old['paired_'+key].sum(),
                                  float32_with_original=old['from_original_'+key].sum()))
        for label,sub in [('seven',q),('primary',q[q.model.isin(PRIMARY)])]+[(m,q[q.model==m]) for m in REGIMES]:
            for band,v0 in [('all',sub)]+list(sub.groupby(strata(sub.south),observed=True)):
                for scenario,a in v0.groupby('scenario'):
                    a=a.sum(numeric_only=True)
                    for key in BASE:
                        base=a['origin_'+key];ret=a[key];paired=a['paired_'+key];unique=ret+base-paired
                        assert a['delta_'+key]==unique-paired
                        r=dict(site=site,drift=label,band=band,scenario=scenario,event=key,n=a.n,
                              original=base,updated=ret,both=paired,original_only=base-paired,updated_only=ret-paired,
                              fraction=paired/base if base else np.nan,jaccard=paired/unique if unique else np.nan,
                              shared=a.shared,original_shared=a['base_common_'+key],updated_shared=a['common_'+key],
                              both_shared=a['both_common_'+key],exit_before_deadline=a['not_seen_before_exit_'+key],
                              north_exit=a['north_'+key])
                        result.append(r)
        d=pd.read_csv(HOME/f'path_separation_{site}.csv.gz')
        cols=[f'b{j:02d}' for j in range(len(EDGES)-1)]
        for label,sub in [('seven',d),('primary',d[d.model.isin(PRIMARY)])]:
            for (tag,day),u in sub.groupby(['scenario','day']):
                a=u.sum(numeric_only=True)
                vals=a[cols].to_numpy(dtype=float)
                assert vals.sum()==a.afloat
                middle=np.searchsorted(np.cumsum(vals),a.afloat*.5)
                breakdown.append(dict(site=site,drift=label,scenario=tag,days=day,n=int(a.n),afloat=int(a.afloat),
                         median_lower=EDGES[middle],median_upper=EDGES[middle+1],
                         **{f'under{k}km':vals[EDGES[1:]<=k].sum()/a.afloat for k in [1,5,10,25,50,100,200,500]}))
    c=pd.DataFrame(check)
    c.to_csv(HOME/'precision_check.csv',index=False)
    a=pd.DataFrame(result);b=pd.DataFrame(breakdown)
    a.to_csv(HOME/'flap_pairs.csv',index=False,float_format='%.7g')
    b.to_csv(HOME/'flap_separation.csv',index=False,float_format='%.6f')
    return a,b
def main():
    s=io();d,v=band_table(s);a,b=paired()
    cols=['grid','band','n','bernache_coast25_0','bernache_coast25_90','bernache_wet25_1','pemba_coast25_0','pemba_coast25_90','pemba_wet25_1','kojani_wet25_1']
    print(v.query('drift=="primary"')[cols].round(1).to_string(index=False))
    print(a.query('band=="all" and drift=="seven" and scenario=="fine"')[['site','event','original','updated','both','fraction','jaccard']].round(4).to_string(index=False))
if __name__=='__main__':main()
