"""Repeat the blocked predictions, varying the adjustment time.
Inputs reuse only the matching 21:10 cases from block.py. See ROLL_PLAN.md.
"""
from block import *
TIMES={2010:7800.,2110:11400.,2210:15000.,2255:17700.,2340:20400.}
HOLDS2={**GROUP,'last':('0019',)}
FAM=['angle1','both1']
KEEP='case stamp family mode fl phase slow hold south lon score fit loss_hold loss_abs max_abs n_obs boundary clip flag turn change mach slack tm seed delay_2241 hz_2241 hz_2314 delay_0011 hz_0011 delay_0019'.split()
FOLDER=CACHE/'moving'
def new(fl,phase,family,slow,word,stamp):
    h=prepare(fl,phase,family,slow,'all' if word=='last' else word)
    c=replace(h.e.n.c,pivot=TIMES[stamp],hold=HOLDS2[word])
    return replace(h,e=replace(h.e,n=replace(h.e.n,c=c)))
def check_last():
    h=new(350.,'normal','both1',.035,'last',2255)
    q=initial(h).iloc[::15]
    def value():
        return calc(q.south.to_numpy(),q['mode'].map(MODES).to_numpy(int),h,q[h.limits()[0]].to_numpy(),jobs=1)
    a=value()
    before=southmod.BT[6]
    try:
        southmod.BT[6]+=15678.
        assert np.array_equal(value(),a)
    finally:southmod.BT[6]=before
    assert all(not np.any(abs(t-TS)<90.) for t in TIMES.values())
    for word in GROUP:
        assert new(350.,'normal','both1',0.,word,2110)==prepare(350.,'normal','both1',0.,word)
def run(words):
    check_last()
    FOLDER.mkdir(exist_ok=True)
    t0=time.perf_counter()
    source=''.join(hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ('south.py','block.py','rolling.py','low.py','cruise.py','north.py','early.py','boeing.py','table4.csv','cruise_grid.py'))
    for word in words:
        frames=[]
        for stamp in TIMES:
            if word!='last' and stamp==2110:
                old=pd.read_csv(ROOT/f'block_{word}.csv.gz')
                part=old[old.family.isin(FAM)].copy()
            else:
                frames2=[]
                for j,key in enumerate(product(LEVELS,PHASES,FAM,(0.,.035),[word])):
                    h=new(*key,stamp)
                    digest=hashlib.sha256((source+str(h)).encode()).hexdigest()[:24]
                    file=FOLDER/(digest+'.csv')
                    if not file.exists():
                        z=fit(h,iterations=23,jobs=8,profile=True,start=initial(h))
                        assert len(z)==len(S)*5
                        z.to_csv(file.with_suffix('.tmp'),index=False)
                        file.with_suffix('.tmp').replace(file)
                    a=pd.read_csv(file)
                    for k,v in zip(['fl','phase','family','slow','hold'],key):a[k]=v
                    frames2.append(losses(a,HOLDS2[word]))
                part=pd.concat(frames2,ignore_index=True)
            part['stamp']=stamp
            part['case']=[f'{word}_{stamp}_{i:04}' for i in range(len(part))]
            frames.append(part)
            print(word,stamp,len(part),sum(part.flag!=0),round(time.perf_counter()-t0,1),flush=True)
        d=pd.concat(frames,ignore_index=True)
        assert len(d)==46800 and not d.duplicated(['family','fl','phase','mode','south','hold','slow','stamp']).any()
        d.to_csv(FOLDER/f'raw_{word}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
        d[KEEP].to_csv(ROOT/f'roll_{word}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':run(sys.argv[1:] or list(HOLDS2))
