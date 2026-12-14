"""Repeat nested predictions with two-minute cadence, excluding turns crossing observation times."""
from predictive import *
def alltimes(dt=120):
    times=np.unique(np.r_[np.arange(6180.,22260.,dt),11400.])
    return [float(t) for t in times if np.min(abs(t-TS))>60.]
def main():
    now=time.time()
    root=CACHE/'pivot';root.mkdir(exist_ok=True)
    src=digest()+hashlib.sha256((ROOT/'early.py').read_bytes()+(ROOT/'pivot_scan.py').read_bytes()).hexdigest()
    times=alltimes()
    print('times',len(times),[utc(t) for t in times[:3]],flush=True)
    allq=[]
    for hold in HOLDS:
        for family in ['angle','both']:
            e=design('shift',hold,family+'1')
            for t in times:
                spec=replace(e,n=replace(e.n,c=replace(e.n.c,pivot=t)))
                filename=root/(hashlib.sha256((src+str(spec)).encode()).hexdigest()[:18]+'.csv')
                if filename.exists():a=pd.read_csv(filename)
                else:
                    a=best(solveearly(spec,lat=[26.,32.,35.,38.,40.],seeds=2,iterations=19,jobs=5))
                    a.to_csv(filename.with_suffix('.tmp'),index=False)
                    filename.with_suffix('.tmp').replace(filename)
                a=a.copy()
                for name,value in [('hold',hold),('pivot',t),('family',family)]:a[name]=value
                allq.append(a)
            a=best(pd.concat(allq[-len(times):],ignore_index=True)).iloc[0]
            print(hold,family,round(time.time()-now,1),a['mode'],utc(a['pivot']),
                  round(a.south,3),round(a.score,4),a.boundary,flush=True)
    v=pd.concat(allq,ignore_index=True)
    v.to_csv(ROOT/'pivot_all.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    # Retest the best three times and all their modes from a broader collection of seeds.
    final=[]
    for (hold,family),g in v.groupby(['hold','family']):
        for t in g.sort_values('score').drop_duplicates('pivot')['pivot'].iloc[:3]:
            e=design('shift',hold,family+'1')
            e=replace(e,n=replace(e.n,c=replace(e.n.c,pivot=t)))
            a=best(solveearly(e,lat=[24.,29.,32.,34.,36.,38.,40.],seeds=4,iterations=30,jobs=6,step=40.,step_turn=4.5)).copy()
            a['hold']=hold;a['pivot']=t;a['family']=family;a['pivot_utc']=utc(t)
            a['bt']=a['delay_'+hold] if hold not in ('none','C1','2314') else np.nan
            a['bf']=a.call1 if hold=='C1' else a['hz_'+hold] if hold not in ('none','0019') else np.nan
            a['loss']=(a.bt.fillna(0)/(62. if hold=='0019' else 29.))**2+(a.bf.fillna(0)/7.)**2
            final.append(a)
    a=pd.concat(final,ignore_index=True)
    a.to_csv(ROOT/'pivot_recheck.csv',index=False,float_format='%.7f')
    z=best(a,('family','hold')).sort_values(['family','hold'])
    z.to_csv(ROOT/'pivot_best.csv',index=False,float_format='%.7f')
    print(z[['hold','family','mode','pivot_utc','south','lon','mach','turn','change','loss','boundary']].round(3).to_string(index=False))
    print(len(v),len(z),z.groupby('family').loss.sum(),time.time()-now)
if __name__=='__main__':main()
