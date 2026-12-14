"""Test drift to recovered debris sites. Site centroids from F. Lilani (CC BY 4.0), see FLAPS.md."""
from reunion import *
REGIMES=['wind010','wind012','stokes','current','wind005','stokes05','wind020']
SITES={'bernache':(57.7016,-20.0255,5,'2016-05-10',4),'pemba':(39.799,-5.169,6,'2016-06-20',3),
       'daghatane':(33.641,-25.044,1,'2015-12-27',2),'paluma':(35.317,-21.998,1,'2016-02-27',2),
       'rodrigues':(63.443,-19.709,7,'2016-03-30',4),'riake':(49.899,-16.904,8,'2016-06-06',3)}
def cutoff(day,zone):return (date.fromisoformat(day)-date(2014,3,8)).days+1-zone/24
def report(z,h):
    # Each particle can contribute once per site per metric, at most.
    ans={}
    x,y,day,code=z[:,:4].T
    for name,idx in [('wet',code==0),('land',code>0),('exit',code<0),('aus',code==2),('mad',code==3),
                     ('aus508',(code==2)&(day<=508.25)),('aus365',(code==2)&(day<=365)),('africa',code==1)]:
        ans[name]=int(idx.sum())
    assert ans['wet']+ans['land']+ans['exit']==len(z)
    for name,(xx,yy,coast,found,tz) in SITES.items():
        limit=cutoff(found,tz)
        early=day<limit
        d=hav(x,y,xx,yy)
        def count(label,mask):ans[name+'_'+label]=int(mask.sum())
        count('censored',(code<0)&early)
        count('late25',(d<=25)&(code>0)&~early)
        count('australia',(code==2)&early)
        for w in (0,30,90):
            m=early&(code>0)
            if w:m&=day>=limit-w
            count('main'+str(w),m&(code==coast))
            for dist in [15,25,50]:
                count(f'coast{dist}_{w}',m&(d<=dist))
        if name not in ('bernache','pemba'):continue
        k=int(np.ceil(limit-T0));a=h[:k]
        close=(np.abs(a[:,:,0]-xx)<=1.6)&(np.abs(a[:,:,1]-yy)<=1.5)
        j,i=np.where(close)
        dd=hav(a[j,i,0],a[j,i,1],xx,yy)
        ok=(code>=0)&early&(d<=150)
        dd=np.r_[dd,d[ok]];i=np.r_[i,np.where(ok)[0]];when=np.r_[T0+j,day[ok]]
        assert np.all(when<limit)
        for dist in (50,150):
            q=dd<=dist;idx=i[q];times=when[q]
            first=np.full(len(z),np.inf);last=np.full(len(z),-np.inf)
            np.minimum.at(first,idx,times);np.maximum.at(last,idx,times)
            count(f'near{dist}_0',np.isfinite(first))
            for w in (30,90):
                count(f'near{dist}_{w}',last>=limit-w)
                count(f'first{dist}_{w}',(first>=limit-w)&np.isfinite(first))
        assert ans[name+'_coast25_0']<=ans[name+'_coast50_0']<=ans[name+'_near50_0']<=ans[name+'_near150_0']
    return ans
def run(n=100000,tag='flaps',seed=5512,models=REGIMES,lats=LATS,K=300,capture=1.,grid=100,dt=.25,jobs=6):
    e=Engine('full',grid=grid,jobs=jobs)
    assert n%BATCH==0 and e.end>=968.75+T0
    folder=CACHE/tag;folder.mkdir(exist_ok=True)
    rows=[];clock=time.time()
    for model in models:
        for south in lats:
            path=folder/f'{model}_{south:.2f}.json'
            cfg=dict(south=south,model=model,n=n,seed=seed,K=K,capture=capture,grid=grid,dt=dt)
            if path.is_file():
                r=json.loads(path.read_text())
                assert all(r[k]==v for k,v in cfg.items())
            else:
                r=cfg.copy();end=[]
                for a in range(0,n,BATCH):
                    p=start(south,BATCH,a,model,seed,K,capture)
                    z,h=e.positions(p,968.75,h=dt,stride=round(1/dt),seed=seed+391)
                    assert h.shape==(969,BATCH,2)
                    stats=report(z,h)
                    for k,v in stats.items():r[k]=r.get(k,0)+v
                    end.append(z[:,:4].astype('f'))
                np.savez_compressed(path.with_suffix('.npz'),z=np.concatenate(end))
                path.write_text(json.dumps(r,indent=2))
            rows.append(r)
            print(model,south,r['bernache_coast25_0'],r['pemba_coast25_0'],r['aus'],round(time.time()-clock,2),flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(HOME/f'{tag}.csv',index=False)
    return df
if __name__=='__main__':
    if 'test' in sys.argv:run(n=5000,tag='test_flaps',models=REGIMES[:2],lats=[33.4])
    else:run()
