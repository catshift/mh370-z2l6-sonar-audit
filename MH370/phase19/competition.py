"""Same search budget for every equal-or-brighter cluster, plus three replacement nights."""
from ray import *
from overpass import scan
def targets():
    r=pd.read_csv(orbit.HOME/'regional.csv').query('threshold>.7')
    q=r[['component','x','y','peak']].copy()
    q['delta']=0
    extra=pd.read_csv(HERE.parent/'phase21'/'controls.csv').query(
        "hold=='last' and cap==10 and pool=='any' and km<1 and delta!=0").copy()
    w=extra.rename(columns={'source_x':'x','source_y':'y'})[['delta','x','y','peak']].copy()
    w['component']=np.arange(16,16+len(w))
    ref=pd.DataFrame([dict(component=0,delta=0,x=BASE.x,y=BASE.y,peak=q.loc[q.component==5,'peak'].iloc[0])])
    v=pd.concat((ref,q,w),ignore_index=True)
    assert (v.component.to_numpy()==np.arange(19)).all()
    v['t']=BASE.t+scan(v.x.to_numpy(),v.y.to_numpy())
    assert np.min(v.t)>no.TRISE and np.max(v.t)<no.TCLOSE
    return v
class Group:
    vector=Sight.vector
    def __init__(self,i,defs):
        self.i=i
        self.defs=defs
        self.t,self.x,self.y=defs[0][:,i]
    def take(self,i):
        return Group(self.i[i],self.defs)
    def project(self,z):
        c=self.defs[1][self.i]
        v=z[:,9,None]
        w=((c[:,3]*v+c[:,2])*v+c[:,1])*v+c[:,0]
        return z[:,0]-(w[:,0]-self.x),z[:,1]-(w[:,1]-self.y)
def experiment(limit=0):
    v=targets()
    csv(v,'alternatives.csv','%.11g')
    rays=[Ray(x=r.x,y=r.y,t=r.t) for r in v.itertuples()]
    defs=v[['t','x','y']].to_numpy().T,np.array([r.coeff for r in rays])
    kdir=CACHE/'compete';kdir.mkdir(exist_ok=True)
    hsh=sha256(v.to_csv(index=False).encode()+b''.join(p.read_bytes() for p in [
        Path(__file__),HERE/'constrain.py',HERE/'replay.py',HERE/'ray.py',HERE/'overpass.py',orbit.HOME/'orbit.py']))
    ref=pd.read_csv(HERE/'ray_last.csv.gz').set_index('case')
    a=data('last')
    records=[]
    start=time.monotonic()
    for ii,(k,g) in enumerate(a.groupby(KEYS,sort=False)):
        if limit and ii==limit:return
        h=model(*k)
        key=sha256(hsh.digest()+str(h).encode()+g[['case','score']].to_csv(index=False).encode()).hexdigest()[:24]
        out=kdir/f'{key}.csv.gz'
        if not out.exists():
            i=np.repeat(np.arange(len(v)),len(g))
            z=pd.concat([g]*len(v),ignore_index=True)
            b=profile(h,z,sight=Group(i,defs),jobs=9)
            b['component']=i
            b['pre_error']=np.nan
            b['hold_cost']=(b.delay0019/62.)**2
            b['pre_error']=b.score-b.pre_score
            tmp=out.with_suffix('.tmp.gz')
            fields=('component case mode fl phase family slow stamp south lon combined score pre_score pre_error miss '
                's_south s_north s_motion slack clip kg max_mach min_mach bank delay0019 hold_cost flag boundary '
                'az gs55 tm kt angle turn change mach detour k_initial descent loss call1').split()
            b.reindex(columns=fields).to_csv(tmp,index=False,float_format='%.11g')
            tmp.replace(out)
        q=pd.read_csv(out)
        b=q[q.component==0]
        dif=abs(b.combined.to_numpy()-ref.loc[b.case,'combined'].to_numpy())
        if ii%5==0 or ii<2:print(ii,k,'min',q.combined.min(),'compare',np.max(dif),'seconds',round(time.monotonic()-start,1),flush=True)
        assert not q.flag.any()
        records.append(q)
    q=pd.concat(records,ignore_index=True)
    assert len(q)==19*51480
    ref2=q[q.component==0].copy()
    ref2['diff']=ref2.combined.to_numpy()-ref.loc[ref2.case,'combined'].to_numpy()
    print('QA score deviations',ref2['diff'].abs().quantile([0,.5,.95,.999,1.]))
    assert abs(ref2.combined.min()-ref.combined.min())<.01
    csv(ref2.nlargest(12,'diff'),'comparison_check.csv')
    q=q.sort_values('combined')
    s=q.groupby(['component','phase','family','south']).head(1)
    csv(s,'alternative_latitudes.csv.gz')
    z=q.groupby(['component','phase','family']).head(1)
    csv(z,'alternative_families.csv')
    b=q.groupby('component').head(1)
    csv(b,'alternative_best.csv')
    print(b[['component','case','phase','family','south','score','miss','hold_cost','combined']].round(3).to_string(index=False))
if __name__=='__main__':experiment(int(sys.argv[1]) if len(sys.argv)>1 else 0)
