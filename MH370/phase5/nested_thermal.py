"""Reconstruct the 155-day histories of every qualifying endpoint after a fine/coarse replay."""
from nested import scenarios,SPLIT
from history import *
def reassemble(tag='main'):
    sea=SST()
    gs=scenarios(4)
    df=pd.read_csv(HOME/f'nested_hits_{tag}.csv.gz')
    out=[]
    for kind in ['coarse','fine']:
        ok=(df[kind+'_code']==4)&(df[kind+'_t']>=TEND-20)&(df[kind+'_km']<=15)
        a=df[ok].reset_index(drop=True)
        m=np.zeros((len(a),15))
        w=np.zeros((len(a),7))
        for (south,model),r in a.groupby(['south','model']):
            source=CACHE/f'run_{tag}'/f'{model}_{south:.2f}.npz'
            b=np.load(source)['nested']
            ind=np.searchsorted(b[:,0],r.key)
            m[r.index]=b[ind]
            w[r.index]=models[model]
        assert np.array_equal(m[:,0],a.key)
        assert np.allclose(a.x447,m[:,-2],rtol=0.,atol=1.e-8)
        seed={'main':4386,'repeat':96201}[tag]+391
        p=params(m[:,1],m[:,2],T0,'current',K=300,key=m[:,0]);p[:,3:10]=w
        g,h0=gs['global_replay'].positions(p,SPLIT,h=.25,stride=4,seed=seed,first=258*4)
        assert not g[:,3].any() and np.array_equal(h0[-1],m[:,-2:])
        p[:,:2]=m[:,-2:];p[:,2]=SPLIT+T0
        z,h=gs[kind].positions(p,TEND-SPLIT,stride=4,seed=seed,skip=SPLIT*4)
        assert np.all(z[:,3]==4) and np.allclose(z[:,2],a[kind+'_t'],atol=1.e-7,rtol=0)
        assert np.allclose(hav(z[:,0],z[:,1],*NOMINAL),a[kind+'_km'],atol=1.e-7,rtol=0)
        hh=np.concatenate([h0[:-1],h]).transpose(1,0,2)
        assert hh.shape==(len(z),251,2)
        meta=np.column_stack([m[:,:3],z])
        q=shore_stats(meta,kind)
        q['model']=a.model;q['south']=a.south
        s=evaluate(sea,meta,hh,z[:,2],q,True)
        out.append(s)
        print(tag,kind,len(s),'unusable',s.archive155.isna().sum(),'joint',((s.archive155<1)&(s.archive49<1)).sum(),flush=True)
    result=pd.concat(out,ignore_index=True)
    result.to_csv(HOME/f'nested_shell_{tag}.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    result['joint']=(result.archive155<1)&(result.archive49<1)
    ids=['south','model','key']
    wide=result.pivot(index=ids,columns='tag',values='joint')
    print('same sample',len(wide.dropna()),wide.dropna().all(axis=1).sum())
if __name__=='__main__':
    for job in ['main','repeat']:reassemble(job)
