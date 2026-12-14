"""Sub-grid perturbations after the rolling experiment. See LOCAL_TIME_PLAN.md."""
from rolling import *
EXTRA=[2000,2020,2050,2100,2105,2115,2120,2130]
ALLT=sorted(list(TIMES)+EXTRA)
LOCAL=CACHE/'times';LOCAL.mkdir(exist_ok=True)
def timecase(fl,phase,family,slow,word,stamp):
    h=new(fl,phase,family,slow,word,2110)
    when=((stamp//100-18)*60.+stamp%100)*60.
    assert min(abs(TS-when))>90.
    return replace(h,e=replace(h.e,n=replace(h.e.n,c=replace(h.e.n.c,pivot=when))))
def run_local(words):
    start=time.perf_counter()
    src=''.join(hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ('south.py','block.py','rolling.py','low.py','cruise.py','north.py','early.py','boeing.py','table4.csv','cruise_grid.py','local_time.py'))
    for word in words:
        pieces=[]
        for stamp in EXTRA:
            a=[]
            for key in product(LEVELS,PHASES,FAM,(0.,.035),[word]):
                h=timecase(*key,stamp)
                digest=hashlib.sha256((src+str(h)).encode()).hexdigest()[:28]
                file=LOCAL/(digest+'.csv')
                if not file.exists():
                    u=initial(h)
                    v=u[u.south.between(34.,36.5)].copy()
                    z=fit(h,iterations=23,jobs=6,profile=True,start=v)
                    assert len(z)==30
                    z.to_csv(file.with_suffix('.partial'),index=False)
                    file.with_suffix('.partial').replace(file)
                df=pd.read_csv(file)
                for k,t in zip(['fl','phase','family','slow','hold'],key):df[k]=t
                a.append(losses(df,HOLDS2[word]))
            p=pd.concat(a,ignore_index=True)
            assert len(p)==1440 and (p.flag==0).all()
            p['stamp']=stamp;p['case']=[f'{word}_{stamp}_{i:04}' for i in range(len(p))]
            pieces.append(p)
            print(word,stamp,len(p),round(time.perf_counter()-start,2),flush=True)
        g=pd.concat(pieces,ignore_index=True)
        assert len(g)==11520
        g.to_csv(LOCAL/f'add_{word}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
        g[KEEP].to_csv(ROOT/f'times_{word}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':run_local(sys.argv[1:] or ['d','a','all','from22','from23','last','b','c'])
