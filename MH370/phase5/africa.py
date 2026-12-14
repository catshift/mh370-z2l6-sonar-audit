"""A falsification check using the early Mozambique report and leeway uncertainty."""
from flaps import *
SEED=277641
N=100000
DEADLINES={k:cutoff(*SITES[k][3:]) for k in ['daghatane','paluma']}
DATES=['2015-07-01','2015-10-01','2015-12-01','2015-12-28','2016-02-28']
CASES={k:(float(k)/10000,0,0,300,0) for k in ['120','150','200','250','300']}
CASES.update({'ccw':(.02,15,0,300,0),'cw':(.02,-15,0,300,0),'waves':(.005,0,1.,300,0),
              'drop60':(.03,0,0,300,60),'drop180':(.03,0,0,300,180),
              'slowK':(.015,0,0,100,0),'fastK':(.015,0,0,900,0)})
def initial(south,key,n=N):
    wind,angle,wave,K,split=CASES[key]
    return start(south,n,0,flow(wind,angle,wave=wave),SEED,K)
def run_to(e,p,key,end=722,history=0):
    split=CASES[key][-1]
    if not split or end<=split:return e.positions(p,end,h=.25,stride=history,seed=SEED+391)
    z,h=e.positions(p,split,h=.25,stride=history,seed=SEED+391)
    ok=z[:,3]==0
    pp=p[ok].copy();pp[:,:3]=z[ok,:3]
    pp[:,3:10]=flow(.012)
    if len(pp):z[ok],g=e.positions(pp,end-split,h=.25,stride=history,seed=SEED+391,skip=split*4)
    if history:
        assert (split*4)%history==0
        hh=np.full((int((end-split)*4/history),len(p),2),np.nan,'f')
        if ok.any():hh[:,ok]=g[1:]
        h=np.concatenate([h,hh])
    return z,h
def metrics(z):
    x,y,t,c=z[:,:4].T
    a={'n':len(c),'wet':int((c==0).sum()),'land':int((c>0).sum()),'exit':int((c<0).sum())}
    assert a['n']==a['wet']+a['land']+a['exit']
    for day in DATES:
        cutoff_=(date.fromisoformat(day)-date(2014,3,8)).days-2/24.
        for name,ok in [('af',(c==1)&(y>=-35)),('moz',(c==1)&(y>=-26.85)&(y<=-10.45)&(x>=32.)),
                ('au',c==2),('mad',c==3),('exit',c<0)]:
            a[name+'_'+day.replace('-','')]=int((ok&(t<cutoff_)).sum())
    for loc,deadline in DEADLINES.items():
        d=hav(x,y,*SITES[loc][:2])
        for r in [15,25,50,100,250]:
            for w in [0,90,30]:
                valid=(c>0)&(t<deadline)&(d<=r)
                if w:valid&=t>=deadline-w
                a[f'{loc}_{r}_{w}']=int(valid.sum())
    return a
def one(e,south,key,n=N):
    folder=CACHE/'africa';folder.mkdir(exist_ok=True)
    path=folder/f'{key}_{south}_{n}.npz'
    if path.is_file():
        a=np.load(path)
        assert a['seed']==SEED and np.array_equal(a['pars'],CASES[key]) and len(a['z'])==n
        z=a['z']
    else:
        p=initial(south,key,n)
        z,h=run_to(e,p,key)
        z=z[:,:4]
        np.savez_compressed(path.with_suffix('.tmp.npz'),seed=SEED,pars=CASES[key],z=z)
        path.with_suffix('.tmp.npz').replace(path)
    return dict(south=south,variant=key,seed=SEED,**metrics(z))
def run():
    e=Engine('full',jobs=8)
    t=time.time();data=[]
    for key in CASES:
        for south in range(26,41):
            z=one(e,south,key);data.append(z)
            print(key,south,z['daghatane_25_0'],z['paluma_25_0'],round(time.time()-t,1),flush=True)
        pd.DataFrame(data).to_csv(CACHE/'africa_tmp.csv',index=False)
    pd.DataFrame(data).to_csv(HOME/'africa.csv',index=False)
if __name__=='__main__':run()
