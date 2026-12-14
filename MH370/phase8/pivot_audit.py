"""An exactly matched control for the 131-time scan. Retain alternate local minima by mode."""
from pivot_scan import *
def runall():
    a=pd.read_csv(ROOT/'pivot_all.csv.gz',dtype={'hold':str})
    assert len(a)==131*5*2*9 and a.flag.max()==0
    rows=[]
    cache=CACHE/'audit';cache.mkdir(exist_ok=True)
    src=digest()+hashlib.sha256((ROOT/'early.py').read_bytes()+(ROOT/'pivot_audit.py').read_bytes()).hexdigest()
    t0=time.time()
    for (hold,family),v in a.groupby(['hold','family']):
        keys=[design('shift',hold,family+str(i)).n.c.pivot for i in range(5)]
        times=set(keys)
        for mode,g in v.groupby('mode'):
            times.update(g.nsmallest(2,'score')['pivot'])
        times.update(v.sort_values('score').drop_duplicates('pivot')['pivot'].head(6))
        e=design('shift',hold,family+'1')
        for t in sorted(times):
            spec=replace(e,n=replace(e.n,c=replace(e.n.c,pivot=t)))
            f=cache/(hashlib.sha256((src+str(spec)).encode()).hexdigest()[:20]+'.csv')
            if not f.exists():
                z=solveearly(spec,lat=[24.,29.,32.,34.,36.,38.,40.],seeds=4,iterations=30,jobs=5,step=40.,step_turn=4.5)
                z=best(z)
                z.to_csv(f.with_suffix('.tmp'),index=False)
                f.with_suffix('.tmp').replace(f)
            c=pd.read_csv(f)
            c['hold']=hold;c['family']=family;c['pivot']=t;c['utc_pivot']=utc(t)
            c['coarse']=t in keys;c['fine']=t in alltimes()
            c['bt']=c['delay_'+hold] if hold not in ('none','C1','2314') else np.nan
            c['bf']=c.call1 if hold=='C1' else c['hz_'+hold] if hold not in ('none','0019') else np.nan
            c['loss']=(c.bt.fillna(0)/(62. if hold=='0019' else 29.))**2+(c.bf.fillna(0)/7.)**2
            rows.append(c)
        print(hold,family,len(times),round(time.time()-t0,1),flush=True)
    z=pd.concat(rows,ignore_index=True)
    z.to_csv(ROOT/'pivot_expanded.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    return z
def summary(z):
    rows=[]
    for policy,s1 in [('five',z.coarse),('dense',z.fine),('union',np.ones(len(z),bool))]:
        for law,s2 in [('any',np.ones(len(z),bool)),('geodesic',z['mode']=='geodesic'),('track',z['mode']=='track')]:
            for constraint,s3 in [('any',np.ones(len(z),bool)),('interior',~z.boundary)]:
                q=best(z[s1&s2&s3],('family','hold')).copy()
                q['schedule']=policy;q['law']=law;q['constraint']=constraint
                rows.append(q)
    v=pd.concat(rows,ignore_index=True)
    v.to_csv(ROOT/'pivot_controls.csv',index=False,float_format='%.8f')
    print(v.query("constraint=='any'").groupby(['schedule','law','family']).loss.agg(['count','sum']).round(4))
if __name__=='__main__':summary(runall())
