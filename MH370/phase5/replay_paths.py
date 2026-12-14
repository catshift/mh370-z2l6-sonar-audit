"""Reconstruct the fitted paths and both alternative continuations. Store daily samples, not raw rasters."""
from nested_thermal import *
from datetime import datetime,timedelta
def all_paths():
    eng=scenarios(1)
    sea=SST()
    chosen=pd.read_csv(HOME/'qualifying.csv').query("tag!='coarse'").reset_index(drop=True)
    assert len(chosen)==50
    paths=[];temps=[];meta=[]
    for j,row in enumerate(chosen.itertuples()):
        a=CACHE/f'run_{row.run}'/f'{row.model}_{row.south:.2f}.npz'
        n=np.load(a)['nested']
        m=n[np.searchsorted(n[:,0],row.key)]
        assert m[0]==row.key
        seed=(4386 if row.run=='main' else 96201)+391
        p=params(m[1],m[2],T0,row.model,K=300,key=row.key)
        g,h0=eng['global_replay'].positions(p,SPLIT,stride=4,seed=seed)
        assert np.array_equal(h0[-1,0],m[-2:])
        p[:,:2]=m[-2:];p[:,2]=T0+SPLIT
        idx=f'R{j+1:02}'
        mark=dict(id=idx,run=row.run,model=row.model,south=row.south,key=row.key,fit=row.tag,
                  score=max(row.archive155,row.archive49),G1_S9=row.G1_S9,lag=row.lag,km=row.km)
        for tag in ['coarse','fine']:
            z,h=eng[tag].positions(p,TEND-SPLIT,stride=4,seed=seed,skip=SPLIT*4)
            assert z[0,3]==getattr(row,tag+'_code')
            assert abs(z[0,2]-getattr(row,tag+'_t'))<1.e-6
            samples=h[1:,0]
            wet=np.isfinite(samples[:,0])
            track=samples[wet]
            t=np.r_[SPLIT+T0+1+np.arange(len(track)),z[0,2]]
            if tag=='coarse':
                common=h0[:,0]
                paths.append(pd.DataFrame(dict(id=idx,step='common',day=np.arange(len(common))+T0,lon=common[:,0],lat=common[:,1])))
            pts=np.vstack([track,z[0,:2]])
            paths.append(pd.DataFrame(dict(id=idx,step=tag,day=t,lon=pts[:,0],lat=pts[:,1])))
            mark.update({tag+'_lat':z[0,1],tag+'_lon':z[0,0],tag+'_status':int(z[0,3]),tag+'_day':z[0,2],tag+'_km':getattr(row,tag+'_km')})
            if (row.tag=='fine')!=(tag=='fine'):continue
            if row.tag=='recorded':
                first=params(m[1],m[2],T0,row.model,K=300,key=row.key)
                z,hfit=eng['global_replay'].positions(first,TEND,stride=4,seed=seed)
                assert np.array_equal(z[0],m[3:9])
                full=hfit[:,0]
            else:full=np.concatenate([h0[:-1],h])[:,0]
            mm=np.r_[m[:3],z[0]][None,:]
            hist=full[258:][None,:,:]
            for name,lag,ref in models_of_age()[:3]:
                tt,xx,yy=sample(z[:,2],hist,mm,lag)
                tr=sea(np.minimum(508.,tt),yy,xx)[0]
                value=np.sqrt(np.mean((tr-ref)**2))
                assert abs(value-getattr(row,name))<1.e-6
                temps.append(pd.DataFrame(dict(id=idx,age=name,day=tt[0],days_before=lag,lon=xx[0],lat=yy[0],sst=tr,reference=ref)))
        meta.append(mark)
    fmt=dict(index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    pd.concat(temps).to_csv(HOME/'temperature_paths.csv.gz',**fmt)
    pd.concat(paths).to_csv(HOME/'daily_paths.csv.gz',**fmt)
    q=pd.DataFrame(meta)
    q.to_csv(HOME/'paths.csv',index=False,float_format='%.7f')
    print(q.nsmallest(4,'score')[['id','model','south','fit','score','G1_S9','coarse_km','fine_km']].round(3))
if __name__=='__main__':all_paths()
