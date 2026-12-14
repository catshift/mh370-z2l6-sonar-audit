"""Paired 61-day rerun with identical keys, steps, land mask and a shared regional domain."""
from moz_routes import *
from nested import subset
def mask(z,site,r,w):
    cutoff=DEADLINES[site]
    ok=(z[:,3]>0)&(z[:,2]<cutoff)&(hav(z[:,0],z[:,1],*SITES[site][:2])<=r)
    if w:ok&=z[:,2]>=cutoff-w
    return ok
def trial(eng,site,south,variant,v):
    day=SPLITS[site]
    wind,angle,wave,K,branch=CASES[variant]
    p=params(v[:,1],v[:,2],day+T0,flow(.012 if branch else wind,angle,wave=wave),K=K,key=v[:,0])
    z=v[:,3:7]
    against={}
    for k,e in eng.items():
        q,_=e.positions(p,61,h=.25,seed=SEED+391,skip=day*4)
        against[k]=q[:,:4]
    base=against['coarse']
    # All common-domain stops through the replay date must reproduce, whether relevant or not.
    known=((z[:,2]<=day+61+T0+1e-9)|(base[:,3]>0))&(base[:,3]>=0)&(z[:,3]>=0)
    delta=np.max(abs(base[known]-z[known]),initial=0.)
    assert delta<1e-8,(delta,site,south,variant)
    summary=[]
    sub=np.zeros(len(v),bool)
    for case,q in against.items():
        both=(base[:,3]>=0)&(q[:,3]>=0)
        rec=dict(site=site,south=south,variant=variant,forcing=case,n=len(p),exact_test=known.sum(),
                 error=delta,censored=(q[:,3]<0).sum(),both_in=both.sum(),
                 endpoint_sum=hav(base[both,0],base[both,1],q[both,0],q[both,1]).sum())
        for r,w in [(15,0),(25,0),(50,0),(100,0),(25,30)]:
            ident=str(r)+('_30' if w else '')
            ref=mask(base,site,r,w)
            ok=mask(q,site,r,w)
            rec['orig'+ident]=mask(z,site,r,w).sum()
            rec['hit'+ident]=ok.sum()
            rec['shared'+ident]=(ok&ref).sum()
            rec['enter'+ident]=(ok&~both).sum()
            rec['leave'+ident]=(ref&~both).sum()
            if r==50:sub|=ok
        summary.append(rec)
    tt=pd.DataFrame(dict(site=site,south=south,variant=variant,key=v[sub,0].astype('i8'),x=v[sub,1],y=v[sub,2]))
    for case,z in against.items():
        tt[case+'_code']=z[sub,3].astype('i')
        tt[case+'_day']=z[sub,2]
        tt[case+'_km']=hav(z[sub,0],z[sub,1],*SITES[site][:2])
    return summary,tt
def run():
    a,b=Engine('full',jobs=8),Engine('moz',jobs=8)
    eng={name:subset(a,b,i%2,i//2) for i,name in enumerate(['coarse','current','sea','fine'])}
    print('extents',a.extent,b.extent,flush=True)
    out=[];samples=[];tm=time.time()
    for variant in CASES:
        for south in range(26,41):
            with np.load(CACHE/'moz_routes'/f'entries_{variant}_{south}.npz') as f:
                for site in DEADLINES:
                    rows,t=trial(eng,site,south,variant,f[site])
                    out.extend(rows);samples.append(t)
        print(variant,round(time.time()-tm,1),flush=True)
    q=pd.DataFrame(out)
    q.to_csv(HOME/'moz_replay.csv',index=False,float_format='%.10g')
    pd.concat(samples,ignore_index=True).to_csv(HOME/'moz_replay_hits.csv.gz',index=False,float_format='%.7f',
                          compression=dict(method='gzip',mtime=0))
    agg=q.groupby(['site','forcing']).sum(numeric_only=True)
    agg['km']=agg.endpoint_sum/agg.both_in
    print(agg[['n','censored','exact_test','orig25','hit25','shared25','enter25','leave25','hit25_30','shared25_30','km']].round(2))
if __name__=='__main__':run()
