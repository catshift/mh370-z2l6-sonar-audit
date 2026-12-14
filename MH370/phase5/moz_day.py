"""Four at-sea samples on each local discovery day and sensitivity to uncertain site centroids."""
from moz_replay import *
from pyproj import Geod
G=Geod(ellps='WGS84')
def sample(eng,site,south,variant,v,centers=None):
    day=SPLITS[site]
    wind,angle,wave,K,branch=CASES[variant]
    p=params(v[:,1],v[:,2],day+T0,flow(.012 if branch else wind,angle,wave=wave),K=K,key=v[:,0])
    when=DEADLINES[site]
    times=day+T0+np.arange(240,244)*.25
    assert min(times)>when-1 and max(times)<when
    sel=np.zeros(len(v),bool)
    q={};days={}
    for name,e in eng.items():
        z,h=e.positions(p,61,h=.25,stride=1,first=240,seed=SEED+391,skip=day*4)
        h=h[:4].astype(float)
        assert h.shape==(4,len(v),2)
        for t,pt in zip(times,h):
            assert np.array_equal(np.isfinite(pt[:,0]),z[:,2]>t)
        z[(z[:,3]<=0)|(z[:,2]>=when),:2]=np.nan
        days[name]=z[:,2].copy()
        u=np.concatenate([h,z[None,:,:2]],axis=0)
        for center in (centers or [SITES[site][:2]]):
            sel|=np.any(hav(u[:,:,0],u[:,:,1],*center)<=110.,axis=0)
        q[name]=u
    out=pd.DataFrame(dict(site=site,south=south,variant=variant,key=v[sel,0].astype('i8')))
    for name,h in q.items():
        out[name+'_t']=days[name][sel]
        for i,s in enumerate(['0','1','2','3','land']):
            for j,c in enumerate('xy'):
                out[name+'_'+s+'_'+c]=h[i,sel,j]
    return out
def collect(extra=None,outfile='moz_local.csv.gz'):
    a,b=Engine('full',jobs=9),Engine('moz',jobs=9)
    eng={'coarse':subset(a,b,0,0),'fine':subset(a,b,1,1)}
    rows=[];tm=time.time()
    for variant in CASES:
        for south in range(26,41):
            with np.load(CACHE/'moz_routes'/f'entries_{variant}_{south}.npz') as f:
                for site in DEADLINES:
                    centers=[SITES[site][:2],extra[site]] if extra is not None else None
                    rows.append(sample(eng,site,south,variant,f[site],centers))
        print(variant,round(time.time()-tm,1),flush=True)
    t=pd.concat(rows,ignore_index=True)
    t.to_csv(CACHE/outfile,index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
def count():
    a=pd.read_csv(CACHE/'moz_local.csv.gz',dtype={'variant':str})
    f=pd.read_csv(HOME/'moz_crossings.csv.gz',dtype={'variant':str})
    rows=[];detailed=[]
    for site in DEADLINES:
        x,y=SITES[site][:2]
        tt=a[a.site==site].reset_index(drop=True)
        past=f[(f.site==site)&(f.day<=SPLITS[site]+T0)]
        xy={}
        for case in ['coarse','fine']:
            xy[case]=np.stack([tt[[case+'_'+s+'_'+c for c in 'xy']].to_numpy() for s in ('0','1','2','3','land')])
        for shift in [0,5,10,15,25,50]:
            for az in (range(0,360,15) if shift else [0]):
                xx,yy,_=G.fwd(x,y,az,1000*shift)
                d={k:hav(v[:,:,0],v[:,:,1],xx,yy) for k,v in xy.items()}
                early_dist=hav(past.lon.to_numpy(),past.lat.to_numpy(),xx,yy)
                for radius in [15,25,50]:
                    if radius==50 and shift==50:continue # catalogue limited to <=100 km via spherical distance
                    row=dict(site=site,az=az,shift=shift,radius=radius,lon=xx,lat=yy,prior=np.sum(early_dist<=radius))
                    for metric in ('day','shore','either'):
                        flags={}
                        for case,u in d.items():
                            sl={'day':slice(0,4),'shore':slice(4,5),'either':slice(None)}[metric]
                            flags[case]=v=np.any(u[sl]<=radius,axis=0)
                            row[case+'_'+metric]=v.sum()
                        flags['both']=flags['coarse']&flags['fine']
                        row['both_'+metric]=flags['both'].sum()
                        if shift==0 and radius==25:
                            for key,ids in flags.items():
                                for (variant,s),n in tt[ids].groupby(['variant','south']).size().items():
                                    detailed.append(dict(site=site,metric=metric,case=key,variant=variant,south=s,n=n))
                    rows.append(row)
    q=pd.DataFrame(rows)
    q.to_csv(HOME/'moz_locations.csv',index=False,float_format='%.7f')
    pd.DataFrame(detailed).to_csv(HOME/'moz_day_sparse.csv',index=False)
    for site,u in q[q.radius==25].groupby('site'):
        m=u[u['shift']==0].iloc[0]
        assert m.coarse_shore+m.prior=={'daghatane':4543,'paluma':6806}[site]
        print(m.to_string())
        print(u.groupby('shift')[['prior','coarse_day','fine_day','both_day','coarse_shore','fine_shore']].agg(['min','max']).to_string())
if __name__=='__main__':
    if 'count' not in sys.argv:collect()
    count()
