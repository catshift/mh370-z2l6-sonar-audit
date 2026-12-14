"""Account for unmatched coarse controls, not just the successful regional reproductions."""
from ga_moz import *
from coasts import W,S
def positions():
    earth=Engine('full',jobs=3)
    rows=[]
    for site,xy in ALT.items():
        for code,(x,y) in [('ga',xy),('town',SITES[site][:2])]:
            i=int((x-W)*100);j=int((y-S)*100)
            k,r=np.where((earth.land[j-80:j+81,i-80:i+81]>0)!=(earth.land[j,i]>0))
            d=hav((r+i-80+.5)/100+W,(k+j-80+.5)/100+S,x,y)
            rows.append(dict(site=site,reference=code,lon=x,lat=y,separation_km=G.inv(*xy,*SITES[site][:2])[2]/1000,
                land=int(earth.land[j,i]>0),opposite_grid_center_km=d.min()))
    pd.DataFrame(rows).to_csv(HOME/'ga_moz_markers.csv',index=False,float_format='%.7f')
def check():
    a=Engine('full',jobs=4)
    b=Engine('moz',jobs=4)
    f=pd.read_csv(CACHE/'ga_moz_crossings.csv.gz',dtype={'variant':str})
    t=pd.read_csv(CACHE/'ga_moz_local.csv.gz',dtype={'variant':str})
    rows=[]
    checks=[]
    for site in DEADLINES:
        day=SPLITS[site];w,s,r,u=BOX
        for origin,path,prec in [('ga',CACHE/'ga_moz_crossings.csv.gz',7),('town',HOME/'moz_crossings.csv.gz',6)]:
            g=pd.read_csv(path,dtype={'variant':str})
            near=g[(g.site==site)&(abs(g.day-(T0+day))<1.e-5)]
            for row in near.itertuples():
                exact=np.load(CACHE/'africa'/f'{row.variant}_{row.south}_{N}.npz')['z'][row.index,2]
                old=bool(row.day<=day+T0)
                new=bool(row.day<=round(day+T0,prec))
                assert new==bool(exact<=day+T0+1.e-9)
                checks.append(dict(site=site,reference=origin,south=row.south,variant=row.variant,particle=row.index,
                       radius_km=row.distance_km,exact_day=exact,roundtrip_day=row.day,old_early=int(old),early=int(new)))
        q=t[t.site==site];xx,yy=ALT[site]
        loc=hav(q.coarse_land_x,q.coarse_land_y,xx,yy)
        ok=q[loc<=100]
        ids=set(zip(ok['variant'],ok.key))
        for (variant,south),h in f[(f.site==site)&(f.day>round(T0+day,7))].groupby(['variant','south']):
            p=initial(south,variant)[h['index'].to_numpy()]
            ix=[i for i,x in enumerate(p[:,-1]) if (variant,int(x)) not in ids]
            if not len(ix):continue
            v=p[ix]
            z,_=run_to(a,v,variant,end=day)
            assert np.all(z[:,3]==0)
            for j,(key,pt) in enumerate(zip(v[:,-1],z)):
                x,y=pt[:2];info=h.iloc[ix[j]];flag=w+.4<x<r-.4 and s+.4<y<u-.4
                if flag:
                    wind,angle,wave,K,branch=CASES[variant]
                    q0=params(x,y,T0+day,flow(.012 if branch else wind,angle,wave=wave),K=K,key=key)
                    ans,_=subset(a,b,0,0).positions(q0,61,seed=SEED+391,skip=day*4)
                    assert ans[0,3]<0
                rows.append(dict(site=site,variant=variant,south=south,key=int(key),at_restart_x=x,at_restart_y=y,
                    kept=int(flag),reason='left_replay_box' if flag else 'outside_start_box',lag=info.lag,distance=info.distance_km))
    z=pd.DataFrame(rows,columns='site variant south key at_restart_x at_restart_y kept reason lag distance'.split())
    pd.DataFrame(checks).to_csv(HOME/'ga_moz_rounding.csv',index=False)
    z.to_csv(HOME/'ga_moz_edges.csv',index=False,float_format='%.6f')
    print(z[z.distance<=25].round(3).to_string(index=False))
    h=pd.read_csv(HOME/'ga_moz_summary.csv')
    for row in h.query("reference=='ga' and variant=='all' and band=='all'").itertuples():
        assert len(z[(z.site==row.site)&(z.distance<=row.radius)])==row.unreplayed
if __name__=='__main__':positions();check()
