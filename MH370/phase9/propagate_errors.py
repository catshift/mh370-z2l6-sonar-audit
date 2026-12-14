"""Propagate resampled drifter increments across the entire grid. Reserve independent seeds."""
from errors import *
from summary import groups
REPS=12
KEYS=[(l,52111) for l in LENS]+[(28,68142)]
FOLDER=LOCAL/'resample';FOLDER.mkdir(exist_ok=True)
def model(field,length,seed):
    src=FOLDER/f'{field}_{length}_{seed}.npz'
    if src.is_file():return
    t0=time.time()
    s,r,x,y=releases()
    n=len(s)
    rng=np.random.default_rng([SEED,seed,length])
    work={}
    count=np.zeros((n,len(DAYS)),dtype='i2')
    visits=[]
    exit=np.zeros(n,dtype='i2')
    for it in range(0,REPS,3):
        p=params(np.tile(x,3),np.tile(y,3),T,FLOWS['low'])
        idx=draw(3*n,212,length,rng)
        z,h=simulate(field,p,length,idx,212,1,jobs=6)
        exit+=(z[:,3]!=0).reshape(3,n).sum(0).astype('i2')
        masks=encounter(h)
        v=masks.reshape(len(DAYS),3,n)
        count+=v.sum(1).T.astype('i2')
        visits.append(v.sum(0).astype('u1'))
        def record(name,arr):
            if name not in work:work[name]=np.zeros(n,'i2')
            work[name]+=arr.sum(0).astype('i2')
        record('hit',v.any(0))
        record('multi',v.sum(0)>=2)
        record('early',v[:10].any(0))
        record('late',v[10:].any(0))
        if length==28:
            record('dedup',encounter(h,'dedup').reshape(len(DAYS),3,n).any(0))
            record('close',encounter(h,'close').reshape(len(DAYS),3,n).any(0))
            record('bigger',encounter(h,km=15.).reshape(len(DAYS),3,n).any(0))
            record('smaller',encounter(h,km=-15.).reshape(len(DAYS),3,n).any(0))
        del h
    allv=np.concatenate(visits,axis=0)
    assert allv.shape==(REPS,n) and np.array_equal(allv.sum(0),count.sum(1))
    assert np.array_equal((allv>0).sum(0),work['hit'])
    if length==28:
        for control in ['smaller','dedup','close']:assert (work[control]<=work['hit']).all()
        assert (work['bigger']>=work['hit']).all()
    with src.with_suffix('.tmp').open('wb') as fp:np.savez_compressed(fp,**work,days=count.astype('u1'),stops=exit,values=allv)
    src.with_suffix('.tmp').replace(src)
    print(field,length,seed,round(time.time()-t0,1),exit.sum(),work['hit'].sum(),flush=True)
def summary():
    s,r,x,y=releases()
    bands=groups(s,r)
    totals=[];perday=[];profiles=[];maps=[]
    order=np.arange(len(s)).reshape(-1,10,NX)
    r1=r[:NX]
    for field in FIELDS:
        for length,seed in KEYS:
            meta=dict(field=field,length=length,seed=seed)
            with np.load(FOLDER/f'{field}_{length}_{seed}.npz') as z:
                q={k:z[k]/REPS for k in z.files if k not in ('values','days')}
                v=z['values']
                q['mean']=v.mean(0)
                q['p20']=(1.-.8**v).mean(0)
                q['p50']=(1.-.5**v).mean(0)
                dates=z['days']
            for b,k in bands:
                totals.append(dict(**meta,**b,paths=b['n']*REPS,**{j:w[k].mean() for j,w in q.items()}))
                if b['zone']=='within45':
                    d=dates[k].sum(0)
                    for j,day in enumerate(DAYS):
                        if d[j]>0:perday.append(dict(**meta,**b,day=day,visits=d[j]))
            for j,m in [('centre',abs(r1)<=45),('inner',(r1<-25)&(r1>=-45)),('narrow',abs(r1)<=25),('outer',(r1>25)&(r1<=45))]:
                ix=order[:,:,m]
                a=pd.DataFrame(dict(south=21.125+.25*np.arange(len(ix)),**{k:w[ix].mean((1,2)) for k,w in q.items()}))
                for k,z in meta.items():a[k]=z
                a['zone']=j
                profiles.append(a)
            if length==28:
                for e in range(-45,46,5):
                    ix=order[:,:,abs(r1-e)<=2.5]
                    a=pd.DataFrame(dict(south=21.125+.25*np.arange(len(ix)),nm=e,
                         rate=q['hit'][ix].mean((1,2)),early=q['early'][ix].mean((1,2)),late=q['late'][ix].mean((1,2))))
                    for k,z in meta.items():a[k]=z
                    maps.append(a)
    df=pd.DataFrame(totals)
    df.to_csv(ROOT/'block_bands.csv',index=False,float_format='%.7f')
    for k,v in [('days',pd.DataFrame(perday)),('profiles',pd.concat(profiles,ignore_index=True)),('map',pd.concat(maps,ignore_index=True))]:
        v.to_csv(ROOT/f'block_{k}.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    print('n',len(s)*len(FIELDS)*REPS*len(KEYS))
    b=df.query("zone=='within45'").groupby(['field','band','length']).hit.mean().reset_index()
    print(b.query('length==28').pivot(index='field',columns='band',values='hit').round(3))
    print(b.groupby(['length','band']).hit.mean().unstack().round(3))
def main():
    for l,h in sorted(KEYS,key=lambda v:v[0]!=28):
        for field in FIELDS:model(field,l,h)
    summary()
if __name__=='__main__':main()
