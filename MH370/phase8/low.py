"""Low-Mach/low-altitude challenge, with entire observation windows withheld."""
from cruise_check import *
from predictive import HOLDS
LEVELS=[250.,280.,300.,320.,350.,390.]
FAMILIES=['base','angle1','both1']
PHASES=['normal','late']
S=np.arange(22.,41.01,.5)
def make(fl,phase,family,slow,hold):
    h=build('L350',slow,family,15.,phase)
    e=h.e;n=e.n
    c=replace(n.c,fl=fl,vmin=.50,hold=hold if hold!='C1' else 'none')
    n=replace(n,c=c,c1=0. if hold=='C1' else n.c1)
    return replace(h,e=replace(e,n=n))
def domain(hold):
    return product(LEVELS,PHASES,FAMILIES,(0.,.035),[hold])
def runlow(holds):
    t0=time.time()
    folder=CACHE/'low';folder.mkdir(exist_ok=True)
    src=digest()+''.join(hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in (
            'early.py','predictive.py','cruise.py','boeing.py','table4.csv','cruise_grid.py','low.py'))
    for hold in holds:
        records=[]
        for i,key in enumerate(domain(hold)):
            h=make(*key)
            spec=hashlib.sha256((src+str(h)).encode()).hexdigest()[:24]
            f=folder/(spec+'.csv')
            if not f.exists():
                z=fit(h,lat=S,iterations=23,seeds=3,jobs=7,profile=True)
                assert len(z)==len(S)*5
                z.to_csv(f.with_suffix('.tmp'),index=False)
                f.with_suffix('.tmp').replace(f)
            a=pd.read_csv(f).copy()
            for k,v in zip(['fl','phase','family','slow','hold'],key):a[k]=v
            a['bt']=a['delay_'+hold] if hold not in ('none','C1','2314') else np.nan
            a['bf']=a.call1 if hold=='C1' else a['hz_'+hold] if hold not in ('none','0019') else np.nan
            a['loss_hold']=(a.bt.fillna(0)/(62. if hold=='0019' else 29.))**2+(a.bf.fillna(0)/7.)**2
            records.append(a)
            if i%4==0:print(hold,i,key,round(time.time()-t0,2),a.south.iloc[0],round(a.score.iloc[0],3),flush=True)
        out=pd.concat(records,ignore_index=True)
        out.to_csv(ROOT/f'low_{hold}.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
        print(hold,len(out),round(time.time()-t0,2),int((out.flag!=0).sum()),flush=True)
if __name__=='__main__':runlow(sys.argv[1:] or HOLDS)
