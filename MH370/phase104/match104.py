"""Audit the single row mismatch at the nominal seed. Rescue for attribution only, never for new runs."""
from restore104 import *
def run():
    d=pair()
    u=endpoints()
    b=d[d.viable].reset_index(drop=True)
    assert len(b)==len(u)
    sep0=G.inv(b.arc7_lon,b.arc7_lat,u.arc7_lon,u.arc7_lat)[2]
    print('original',np.sum(sep0>1.e-3),np.flatnonzero(sep0>1.e-3))
    out=[]
    close=b.copy()
    if (sep0>1.e-3).any():
        assert np.all(b.kind[sep0>1.e-3]=='b')
        restore('b',capture=True)
        z=np.load(C104/'last.npz')
        take=z['take'];p=z['p'];ix=z['ix'];ss=z['score'];ancestry=z['ancestry']
        for k in np.flatnonzero(sep0>1.e-3):
            j=b.iloc[k].id
            true=u.iloc[k]
            rank=np.flatnonzero(take==ix[j])[0]
            compare=take[rank-5:rank+6]
            options=predict(p[compare],full=True)
            err=G.inv(np.full(len(options),true.arc7_lon),np.full(len(options),true.arc7_lat),options.arc7_lon,options.arc7_lat)[2]
            choice=err.argmin();sel=compare[choice]
            out.append(dict(row=k,archive_row=int(true.source_row),ordered_rank0=rank,draw=int(j),
                delta_rank=int(choice)-5,original_distance=sep0[k],best_distance=err[choice],delta_coarse_cost=ss[sel]-ss[ix[j]],
                original_cost=ss[ix[j]],neighbour_cost=ss[sel],before=b.iloc[k].chi2_red,after=options.chi2_red.iloc[choice],truth=true.chi2_red))
            print(out[-1])
            assert err[choice]<1.e-3
            ix[j]=sel
            for ii,key in enumerate(['lat0','lon0','track','mach','fl','recover_fl','ld','turn']):close.at[k,key]=p[sel,ii]
            for ii in range(9):close.at[k,'parent'+str(ii)]=ancestry[sel,ii]
        second=predict(p[ix],full=True)
        chosen=close.kind=='b'
        for key in second:close.loc[chosen,key]=second.loc[close.id[chosen],key].values
    if out:pd.DataFrame(out).to_csv(P104/'neighbour.csv',index=False,float_format='%.16g')
    changes=[]
    for label,f in [('blind',b),('aligned',close)]:
        arc=G.inv(f.arc7_lon,f.arc7_lat,u.arc7_lon,u.arc7_lat)[2]
        end=G.inv(f.end_lon,f.end_lat,u.end_lon,u.end_lat)[2]
        chi=abs(f.chi2_red-u.chi2_red)
        fuel=abs(f.fuel_margin_kg-u.fuel_margin_kg)
        changes.append(dict(test=label,rows=len(f),arc_mm=(arc<.001).sum(),end_cm5=(end<.05).sum(),
                   max_arc_m=arc.max(),max_end_m=end.max(),max_cost=chi.max(),max_fuel_kg=fuel.max()))
    print(changes)
    assert (end<.05).all() and chi.max()<1.e-6 and fuel.max()<1.e-4
    pd.DataFrame(changes).to_csv(P104/'match.csv',index=False,float_format='%.12g')
    close['source_row']=u.source_row
    close['original_m']=sep0
    close.to_csv(P104/'aligned.csv.gz',index=False,float_format='%.15g',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':run()
