"""Repeat the imposed 1 km profiles with an independently propagated satellite line of sight."""
from constrain import *
sys.path.insert(0,str(HERE.parent/'phase18'))
import orbit
class Ray(Sight):
    """Cubic interpolation of angles avoids iterative ECEF inversions inside gradient calculations."""
    def __init__(self,x=BASE.x,y=BASE.y,t=BASE.t):
        super().__init__(t,x,y)
        when=orbit.EPOCH[7]+orbit.dt.timedelta(seconds=t-BASE.t)
        _,sat=min(orbit.elements(),key=lambda r:abs(r[0]-orbit.ordinal(when)))
        v=orbit.coord(when,sat)[0]
        levels=np.arange(0.,15.,2.)
        k=np.array([orbit.point((x,y),v,z) for z in levels])
        c=np.polynomial.polynomial.polyfit(levels,k,3)
        self.coeff=c
        zz=np.linspace(0.,14.,31)
        a=np.array([orbit.point((x,y),v,z) for z in zz])
        b=np.polynomial.polynomial.polyval(zz,c).T
        err=geod(a[:,0],a[:,1],b[:,0],b[:,1])
        self.error_m=err.max()*1000.
        assert self.error_m<.01
    def project(self,z):
        a,b=np.polynomial.polynomial.polyval(z[:,9],self.coeff)
        return z[:,0]-(a-self.x),z[:,1]-(b-self.y)
RAY=Ray()
def conditions(hold):
    q=data(hold)
    hsh=sha256(b''.join(p.read_bytes() for p in [Path(__file__),HERE/'constrain.py',HERE/'replay.py',HERE.parent/'phase18'/'orbit.py']))
    folder=CACHE/'ray';folder.mkdir(exist_ok=True)
    st=time.monotonic()
    out=[]
    for i,(k,a) in enumerate(q.groupby(KEYS,sort=False)):
        h=model(*k)
        key=sha256(hsh.digest()+str(h).encode()+a.case.to_csv(index=False).encode()).hexdigest()[:22]
        f=folder/(key+'.csv')
        if not f.exists():
            b=profile(h,a,sight=RAY)
            old=project_saved(a,h,RAY)
            assert (abs(old.score.to_numpy()-a.score.to_numpy())<.0001).all()
            for label in ['x55','y55','km55','px','py','miss','az55','gs55']:
                b['old_'+label]=old[label]
            b.to_csv(f.with_suffix('.tmp'),index=False,float_format='%.11g')
            f.with_suffix('.tmp').replace(f)
        b=pd.read_csv(f)
        out.append(b)
        if i%30==0:print(hold,i,k,round(b.combined.min(),3),round(time.monotonic()-st,1),flush=True)
    q=pd.concat(out,ignore_index=True)
    assert q['case'].is_unique and len(q)==51480
    q.to_csv(CACHE/f'ray_{hold}.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    fields='case hold family fl phase slow stamp mode south combined score pre_score miss old_miss old_px old_py lon x55 y55 km55 az55 gs55 turn change angle mach slack tm kt az detour k_initial descent loss delay0019 flag boundary'.split()
    csv(q[fields],f'ray_{hold}.csv.gz')
    print(q.sort_values('combined').groupby('family').head(1)[fields[:14]].to_string(index=False))
    print(q[q.pre_score<=10].sort_values('old_miss').head(3)[fields[:14]].to_string(index=False))
def fine(hold):
    base=pd.read_csv(CACHE/f'ray_{hold}.csv.gz')
    best=base[(base.phase=='normal')&base.south.between(30,39)&(base.stamp.isin([0,2110,2255]))].sort_values('combined')
    # Three starts at each .5° arc node, allow their latitudes to slide off the grid.
    starts=best.groupby(['south','family','stamp']).head(3)
    parts=[]
    for key,d in starts.groupby(KEYS):
        h=model(*key)
        d=d.copy()
        a=pd.concat([d.assign(sd=s) for s in (.5,1.,3.,10.)])
        f=profile(h,a,sigma=a.sd.to_numpy(),iters=35,step=40.,turnstep=4.5,sight=RAY,free=True)
        f['init_south']=a.south.to_numpy()
        parts.append(f)
    q=pd.concat(parts,ignore_index=True)
    csv(q,f'fine_{hold}.csv.gz')
    print(q.sort_values('combined').groupby(['sigma','stamp']).head(1)
          [['hold','sigma','family','stamp','mode','fl','south','lon','combined','delay0019']].round(4).to_string(index=False))
if __name__=='__main__':
    print('max ray approximation error (m)',RAY.error_m)
    for k in (sys.argv[1:] or ['last','all']):
        if k.startswith('fine'):fine(k.split('_')[1])
        else:
            conditions(k)
            fine(k)
