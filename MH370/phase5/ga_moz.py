"""Paired alternative test at Geoscience Australia's explicitly indicative debris markers."""
from moz_day import *
from moz_stats import band
from ga_public import placemarks
COORD=placemarks()
ALT={'daghatane':COORD[2],'paluma':COORD[3]}
def transits():
    e=Engine('full',jobs=4)
    out=[];t0=time.time()
    for variant in CASES:
        for south in range(26,41):
            x=np.load(CACHE/'africa'/f'{variant}_{south}_{N}.npz')['z']
            out.extend(transit(e,south,variant,x,centers=ALT))
        print(variant,round(time.time()-t0,1),flush=True)
    t=pd.concat(out,ignore_index=True)
    t.to_csv(CACHE/'ga_moz_crossings.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    t=t[t.distance_km<=25].copy()
    t.to_csv(HOME/'ga_moz25.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    print(t.groupby(['site','route']).size())
def local():
    a=pd.read_csv(CACHE/'ga_moz_local.csv.gz',dtype={'variant':str})
    rows=[]
    for site in DEADLINES:
        allhits={}
        for label,f in [('town',HOME/'moz_crossings.csv.gz'),('ga',CACHE/'ga_moz_crossings.csv.gz')]:
            hits=pd.read_csv(f,dtype={'variant':str})
            allhits[label]=hits[hits.site==site].copy()
        tt=a[a.site==site].reset_index(drop=True)
        tt['band']=band(tt.south)
        xy={}
        for case in ['coarse','fine']:
            xy[case]=np.stack([tt[[case+'_'+s+'_'+c for c in 'xy']].to_numpy() for s in ('0','1','2','3','land')])
        for src,(x,y) in [('ga',ALT[site]),('town',SITES[site][:2])]:
            f=allhits[src];f['band']=band(f.south)
            d={k:hav(v[:,:,0],v[:,:,1],x,y) for k,v in xy.items()}
            for r in [15,25,50,100]:
                for region,nt in [('26-32',7),('33-36',4),('37-40',4),('all',15)]:
                    for var in [*CASES,'all']:
                        if r!=25 and var!='all':continue
                        keep=((f.band==region)|(region=='all'))&((f['variant']==var)|(var=='all'))&(f.distance_km<=r)
                        u=f[keep]
                        row=dict(site=site,reference=src,lon=x,lat=y,radius=r,band=region,variant=var,
                            releases=nt*N*(len(CASES) if var=='all' else 1),all_hits=len(u),last90=(u.lag<=90).sum(),
                            last30=(u.lag<=30).sum(),route_n=(u.route=='N').sum(),route_s=(u.route=='S').sum(),
                            early=(u.day<=round(SPLITS[site]+T0,7 if src=='ga' else 6)).sum(),median_lag=u.lag.median(),last_side_changes=(u.route!=u.last_route).sum())
                        m=(((tt.band==region)|(region=='all'))&((tt['variant']==var)|(var=='all'))).to_numpy()
                        for metric in ['shore','day','late30']:
                            flags={}
                            for case,j in d.items():
                                flag=(j[-1]<=r) if metric!='day' else np.any(j[:4]<=r,axis=0)
                                if metric=='late30':flag&=(tt[case+'_t'].to_numpy()>=DEADLINES[site]-30)
                                flags[case]=m&flag
                                row[case+'_'+metric]=(m&flag).sum()
                            row['both_'+metric]=(flags['fine']&flags['coarse']).sum()
                        row['unreplayed']=row['all_hits']-row['early']-row['coarse_shore']
                        assert row['unreplayed']>=0
                        rows.append(row)
    t=pd.DataFrame(rows)
    t.to_csv(HOME/'ga_moz_summary.csv',index=False,float_format='%.7f')
    print(t.query("radius==25 and variant=='all' and band=='all'").round(2).to_string(index=False))
if __name__=='__main__':
    if 'positions' in sys.argv:collect(ALT,'ga_moz_local.csv.gz')
    elif 'transits' in sys.argv:transits()
    else:local()
