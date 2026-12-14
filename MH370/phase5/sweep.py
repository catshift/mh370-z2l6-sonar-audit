"""Stress tests with a common 20,000 initial keys per group. Preserve regional and time windows."""
from reunion import *
PRIMARY=['extra10','extra20','wave10','wave20']
TESTS={
    'reference':{},'no_diffusion':dict(K=0),'tight':dict(K=100),'loose':dict(K=600),
    'half_step':dict(dt=.125),'mask_50':dict(grid=50),'mask_200':dict(grid=200),
    'buffer':dict(buffer=3),'capture20':dict(capture=.2),'arc0':dict(ft=0),
    'arc40':dict(ft=40000),'wide':dict(sig=50)
}
def job(tag,eng,n=20000,seed=4386,latitudes=LATS,models=PRIMARY):
    kw=TESTS[tag].copy()
    grid=kw.pop('grid',100);buf=kw.pop('buffer',0)
    eng.mask(grid,buf)
    folder=CACHE/f'sensitivity_{tag}';folder.mkdir(exist_ok=True)
    a=[]
    for model in models:
        for south in latitudes:
            v=group(eng,south,model,folder,n,seed=seed,save=False,**kw)
            a.append(v|dict(case=tag,buffer=buf))
    return pd.DataFrame(a)
def run(jobs=5):
    eng=Engine('first',jobs=jobs)
    t0=time.time()
    df=pd.read_csv(HOME/'reunion_main.csv')
    out=[]
    # The original run provides the baseline for the same set of random keys.
    a=df[df.model.isin(PRIMARY)].copy();a['case']='reference';a['buffer']=0
    out.append(a)
    for test in list(TESTS)[1:]:
        print('start',test,flush=True)
        r=job(test,eng)
        out.append(r)
        print(test,r[['n','land','land20','ref15_20','ref15_7','near50_20']].sum().to_dict(),round(time.time()-t0,2),flush=True)
        pd.concat(out,ignore_index=True).to_csv(CACHE/'sensitivity.csv',index=False,float_format='%.8g')
    joined=pd.concat(out,ignore_index=True)
    assert len(joined)==len(PRIMARY)*len(TESTS)*len(LATS)
    joined.to_csv(HOME/'sensitivity.csv',index=False,float_format='%.8g')
if __name__=='__main__':run()
