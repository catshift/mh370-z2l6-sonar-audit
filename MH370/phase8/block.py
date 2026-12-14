"""Contiguous window stress. The starting longitude is not the BTO arc."""
from low_check import *
import south as southmod
GROUP={'all':(), 'a':('C1','1941'), 'b':('2041','2141'), 'c':('2241','2314'),
       'd':('0011','0019'), 'from23':('2314','0011','0019'),
       'from22':('2241','2314','0011','0019')}
SCENES=list(GROUP)+['off_'+v for v in ['from23','from22']]
def prepare(fl,phase,family,slow,word):
    hold=GROUP[word.removeprefix('off_')]
    h=make(fl,phase,family,slow,'C1' if 'C1' in hold else 'none')
    h=replace(h,e=replace(h.e,n=replace(h.e.n,c=replace(h.e.n.c,hold=hold))),
        fuel=0. if word.startswith('off_') else 15.)
    return h
def initial(h,seeds=3):
    s,m,r=np.meshgrid(S,list(MODES.values()),np.arange(seeds),indexing='ij')
    s,m,r=[v.ravel() for v in [s,m,r]]
    p=h.e.init(s,m,r)
    assert h.limits()[0][0]=='lon'
    p[:,0]=92.-(s-35.)+np.array([0.,1.,-1.,2.,-2.])[r]
    q=pd.DataFrame(p,columns=h.limits()[0]);q['south']=s;q['mode']=np.array(list(MODES))[m]
    return q
def test():
    for word in SCENES:
        h=prepare(350.,'normal','angle1',0.,word)
        q=initial(h).iloc[::15]
        S=q.south.to_numpy();M=q['mode'].map(MODES).to_numpy(int);P=q[h.limits()[0]].to_numpy()
        def get(h):return calc(S,M,h,P,jobs=1)
        a=get(h)
        oldbt=BT.copy();oldbf=BF.copy()
        try:
            for event in h.e.n.c.hold:
                if event=='C1':assert h.e.n.c1==0.
                else:
                    k=EVENTS.index(event)
                    southmod.BT[k]-=9999.;southmod.BF[k]+=999.
            b=get(h)
            assert np.array_equal(a,b)
        finally:southmod.BT[:]=oldbt;southmod.BF[:]=oldbf
        if word=='all':assert np.array_equal(a,get(make(350.,'normal','angle1',0.,'none')))
        print('tested',word,a.shape,flush=True)
def losses(a,hold):
    values=[]
    for key in hold:
        if key not in ('C1','2314'):values.append(a['delay_'+key]/(62. if key=='0019' else 29.))
        if key!='0019':values.append((a.call1 if key=='C1' else a['hz_'+key])/7.)
    if values:
        v=np.column_stack(values)
        a['loss_hold']=(v*v).sum(1)
        a['loss_abs']=abs(v).sum(1)
        a['max_abs']=abs(v).max(1)
    else:a['loss_hold']=a['loss_abs']=a['max_abs']=0.
    a['n_obs']=len(values)
    return a
def runsets(words):
    test()
    begin=time.perf_counter()
    folder=CACHE/'contiguous';folder.mkdir(exist_ok=True)
    source=''.join(hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ('south.py','block.py','low.py','cruise.py','north.py','early.py','boeing.py','table4.csv','cruise_grid.py'))
    for word in words:
        rows=[]
        for i,key in enumerate(domain(word)):
            h=prepare(*key)
            digest=hashlib.sha256((source+str(h)).encode()).hexdigest()[:24]
            file=folder/(digest+'.csv')
            if not file.exists():
                z=fit(h,iterations=23,jobs=7,profile=True,start=initial(h))
                assert len(z)==len(S)*5
                z.to_csv(file.with_suffix('.tmp'),index=False)
                file.with_suffix('.tmp').replace(file)
            a=pd.read_csv(file).copy()
            for k,v in zip(['fl','phase','family','slow','hold'],key):a[k]=v
            a=losses(a,h.e.n.c.hold)
            rows.append(a)
            if i%8==0:print(word,i,round(time.perf_counter()-begin,1),round(a.score.iloc[0],3),flush=True)
        d=pd.concat(rows,ignore_index=True)
        d['band']=pd.cut(d.south,BINS,labels=NAMES,right=False).astype(str)
        d['initial_mach']=d.mach+d.change.fillna(0.)
        d['case']=['%s_%05d'%(word,i) for i in d.index]
        d.to_csv(ROOT/f'block_{word}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
        print('finished',word,len(d),(d.flag!=0).sum(),round(time.perf_counter()-begin,1),flush=True)
if __name__=='__main__':runsets(sys.argv[1:] or SCENES)
