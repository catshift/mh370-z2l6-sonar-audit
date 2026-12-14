"""WGS84 replay on a halved time step, with and without further optimization."""
from forward import *
from pathlib import Path
KEY=['fl','phase','family','slow','hold','stamp']
def main():
    st=time.monotonic()
    f=pd.read_csv(HOME/'forward_fits.csv.gz')
    a=f[f.hold.eq('last')].copy()
    assert len(a)==14280
    out=[]
    cache=WORK/'repeat';cache.mkdir(exist_ok=True)
    spec=hashlib.sha256(Path(__file__).read_bytes()+(HOME/'forward_fits.csv.gz').read_bytes()).hexdigest()
    for j,(key,z) in enumerate(a.groupby(KEY)):
        path=cache/(hashlib.sha256((str(key)+spec).encode()).hexdigest()[:16]+'.csv')
        if path.is_file():
            out.append(pd.read_csv(path));continue
        h=r.new(*key)
        fields=h.limits()[0]
        assert not z[fields].isna().any().any()
        cases=z.south.to_numpy(),z['mode'].map(r.MODES).to_numpy(int),h,z[fields].to_numpy()
        ck=r.calc(*cases,jobs=7,detail=True)[0]
        assert abs(ck.score-z.score.values).max()<.0002
        fixed=r.calc(*cases,jobs=7,step=40.,turnstep=4.5,detail=True)[0]
        assert not fixed.flag.any()
        allrows=[]
        for _,p in z.groupby(z.groupby(['south','mode']).cumcount()):
            q=p.reset_index(drop=True)
            best=r.fit(h,profile=True,start=q,step=40.,turnstep=4.5,jobs=8,iterations=25)
            w=q.iloc[best.seed].reset_index(drop=True)
            assert len(best)==len(w) and (best.south==w.south).all() and (best['mode']==w['mode']).all()
            assert not best.flag.any()
            best['trajectory']=w.trajectory
            allrows.append(best)
        opt=pd.concat(allrows).set_index('trajectory').loc[z.trajectory].reset_index()
        fixed['trajectory']=z.trajectory.values
        keep='trajectory mode south lon score delay_0011 hz_0011 delay_0019 gs0019 az0019 km0019 slack'.split()
        g=opt[keep+fields[1:]+['boundary']].copy()
        for k in keep[3:]:g['fix_'+k]=fixed[k]
        assert np.max(g.score-g.fix_score)<.00005
        g.to_csv(path,index=False,float_format='%.9f')
        out.append(pd.read_csv(path))
        if j%5==0:print(j,len(z),round(time.monotonic()-st,1),flush=True)
    d=pd.concat(out,ignore_index=True).sort_values('trajectory')
    assert len(d)==len(a) and (d.trajectory.values==a.trajectory.values).all()
    d.to_csv(HOME/'refit.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    print('finished',len(d),round(time.monotonic()-st,1),flush=True)
    for k in ['fix_score','score','fix_delay_0019','delay_0019']:
        print(k,np.percentile(abs(d[k].values-a[k.removeprefix('fix_')].values),[0,50,90,95,99,100]))
if __name__=='__main__':main()
