"""Refine two retained coarse solutions per training condition. No map coordinates."""
from invert import HOME,SOURCE,WORK,pd,np,time,sys,hashlib
from pathlib import Path
import rolling as r
def seeds():
    lst=[]
    for hold in ['last','all']:
        raw=pd.read_csv(r.FOLDER/f'raw_{hold}.csv.gz',low_memory=False)
        src=pd.read_csv(SOURCE/f'roll_{hold}.csv.gz')
        assert list(raw.case)==list(src.case) and np.allclose(raw.score,src.score,atol=1.e-6)
        q=raw[raw.south.between(32,38.5)&raw.flag.eq(0)].sort_values(['score','case'])
        q=q.groupby(['stamp','family','south']).head(2).copy()
        q['rank']=q.groupby(['stamp','family','south']).cumcount()+1
        assert len(q)==280 and q.case.is_unique
        lst.append(q)
    z=pd.concat(lst,ignore_index=True)
    z.to_csv(HOME/'forward_seeds.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
def refine(folder=HOME):
    st=time.monotonic()
    if not (folder/'forward_seeds.csv.gz').exists():seeds()
    z=pd.read_csv(folder/'forward_seeds.csv.gz')
    fkeys=['fl','phase','family','slow','hold','stamp']
    dest=WORK/'refine';dest.mkdir(exist_ok=True)
    stamp=''.join(hashlib.sha256(p.read_bytes()).hexdigest() for p in [folder/'forward_seeds.csv.gz',Path(__file__),
            SOURCE/'cruise.py',SOURCE/'rolling.py',SOURCE/'fly.cpp'])
    groups=list(z.groupby(fkeys))
    print('groups',len(groups),flush=True)
    results=[]
    for i,(args,d) in enumerate(groups):
        h=r.new(*args)
        path=dest/(hashlib.sha256((str(h)+str(args)+stamp).encode()).hexdigest()[:24]+'.csv')
        if path.exists():a=pd.read_csv(path)
        else:
            # Avoid dropping coincident starts at adjacent latitude cells or in the same mode.
            # For fixed-latitude refitting, duplicate (latitude, mode) keys go to separate calls.
            w=d.loc[d.index.repeat(51)].copy().reset_index(drop=True)
            w['parent_s']=w.south
            w['offset']=np.tile(np.arange(-25,26),len(d))
            w.south=np.round(w.south+w.offset/100.,2)
            results_i=[]
            for _,p in w.groupby(w.groupby(['south','mode']).cumcount()):
                p=p.reset_index(drop=True)
                got=r.fit(h,profile=True,start=p,jobs=8,iterations=24)
                assert len(got)==len(p)
                parent=p.iloc[got.seed].reset_index(drop=True)
                assert ((got.south==parent.south)&(got['mode']==parent['mode'])).all()
                for col in fkeys+['case','rank','parent_s','offset']:got[col]=parent[col]
                results_i.append(got)
            a=pd.concat(results_i,ignore_index=True)
            a.to_csv(path.with_suffix('.tmp'),index=False,float_format='%.9f')
            path.with_suffix('.tmp').replace(path)
            a=pd.read_csv(path)
        results.append(a)
        if i%5==0:print(i,len(a),round(time.monotonic()-st,1),flush=True)
    x=pd.concat(results,ignore_index=True)
    assert len(x)==len(z)*51 and not x.duplicated(['case','offset']).any()
    assert (x.flag==0).all()
    x['trajectory']=np.arange(len(x))
    fields='trajectory case hold stamp fl phase family slow rank parent_s offset south lon mode mach angle turn change score delay_0011 hz_0011 delay_0019 gs0019 az0019 km0019 bank slack boundary flag kt az tm detour k_initial descent loss'.split()
    x[fields].to_csv(folder/'forward_fits.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    print(len(x),x.groupby('hold').score.describe(),round(time.monotonic()-st,1),flush=True)
if __name__=='__main__':refine()
