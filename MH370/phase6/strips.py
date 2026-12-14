"""Integrate study regions directly over run-length encoded mosaic gaps, including the outer edge."""
from voids import *
from proximity import shapes,arcline
def integers(region,x,y):
    # Segmentize projected polygon rings prior to returning to geographic coordinates.
    shape=sh.transform(sh.segmentize(region,max_segment_length=.6),base.ll,interleaved=False)
    rings=sh.get_rings(sh.get_parts(shape))
    Xs=[];ys=[]
    for ring in rings:
        coords=np.asarray(ring.coords)
        u=(coords[:,0]-x[0])/step;v=(y[0]-coords[:,1])/step
        top=np.maximum(0,np.ceil(np.minimum(v[:-1],v[1:])).astype('i8'))
        bottom=np.minimum(height,np.ceil(np.maximum(v[:-1],v[1:])).astype('i8'))
        ok=top<bottom
        if not ok.any():continue
        n=(bottom-top)[ok]
        ix=np.repeat(np.flatnonzero(ok),n)
        jj=top[ix]+np.arange(len(ix))-np.repeat(np.cumsum(n)-n,n)
        xs=u[ix]+(jj-v[ix])*(u[ix+1]-u[ix])/(v[ix+1]-v[ix])
        Xs.append(xs);ys.append(jj)
    if not Xs:return np.zeros((3,0),dtype='i8')
    X=np.concatenate(Xs);Y=np.concatenate(ys)
    sort=np.lexsort((X,Y))
    assert np.array_equal(Y[sort[::2]],Y[sort[1::2]])
    ix=np.clip(np.ceil(X[sort]).astype('i8'),0,width)
    return Y[sort[::2]],ix[::2],ix[1::2]
class Measure:
    def __init__(self,phase):
        r,h=read(phase)
        self.x,self.y=grid(phase)
        self.area=cell_area(self.y)/100.
        self.starts=r[:,0].astype('i8')*width+r[:,1]
        self.ends=self.starts+(r[:,2]-r[:,1]+1)
        self.prefix=np.r_[0,np.cumsum(self.ends-self.starts)]
        self.starts=np.r_[self.starts,height*width]
        assert self.prefix[-1]==h[:,0].sum()
    def antiderivative(self,u):
        k=np.searchsorted(self.ends,u,side='right')
        return self.prefix[k]+np.maximum(u-self.starts[k],0)
    def calc(self,region,validate=False):
        if region.is_empty:return 0,0
        j,l,r=integers(region,self.x,self.y)
        if validate and len(j):
            ix=np.random.default_rng(433).choice(len(j),size=1000)
            m=(r[ix]-l[ix])>0;ii=ix[m]
            assert sh.contains_xy(region,*base.xy(self.x[(l[ii]+r[ii]-1)//2],self.y[j[ii]])).mean()>.999
        count=self.antiderivative(j*width+r)-self.antiderivative(j*width+l)
        assert (count>=0).all() and (count<=r-l).all()
        inside=(r-l)@self.area[j]
        seen=(r-l-count)@self.area[j]
        return seen,inside
def centre_circle(radius):
    az=np.arange(0,360,.2)
    a,b,_=GEOD.fwd(np.full(len(az),center[0]),np.full(len(az),center[1]),az,np.full(len(az),radius*1852.))
    return sh.Polygon(np.column_stack(base.xy(a,b)))
def lookup(phase=0):
    m=Measure(phase)
    labels=[]
    def measure(title,region,ft=0,side=0,validate=False):
        seen,inside=m.calc(region,validate)
        # Region outside fixed grid is blank in the direct mosaics.
        rec=dict(region=title,phase=phase,ft=ft,side_nm=side,area=region.area,inside=inside,seen=seen,blank=region.area-seen)
        labels.append(rec)
        return rec
    compare=shapes('OI18')
    ship=shapes('ship25')
    for radius in (5,10,20,40):
        circle=centre_circle(radius)
        measure('review',circle,side=radius,validate=True)
    for ft in [40000,20000,0]:
        for nm in (15,25,35):
            strip=arcline(ft).buffer(nm*1.852).intersection(base.box(-36,-33))
            measure('strip',strip,ft,nm,True)
            for key,a in [('OI18',compare),('OI18minus2',compare.buffer(-2)),('OI18plus2',compare.buffer(2)),('plusShip25',compare.union(ship))]:
                measure(key,strip.difference(a),ft,nm)
    q=pd.DataFrame(labels)
    q.to_csv(HOME/f'grid_coverage_{phase}.csv',index=False,float_format='%.6f')
    print(q.query("region=='review' or (ft==40000 and side_nm<=25)").round(3).to_string(index=False),flush=True)
    return q
def old_check():
    a=shapes('ATSB')
    sh.prepare(a)
    s=pd.read_csv(HOME/'void_audit.csv')
    s['mapped_inside']=sh.contains_xy(a,*base.xy(s.x.to_numpy(),s.y.to_numpy()))
    s['passed']=(s[['min_radius_m','native_clear_m']].min(axis=1)>=100)&(s.web_core==0)
    s['scenario']=(s.passed&s.y.between(-36,-33)&(s.arc_40000_nm<=25)&(s.OI18_nearest_km>2)&(s.ship25_nearest_km>5))
    s.to_csv(HOME/'void_ranking.csv',index=False,float_format='%.7f')
    print(s.groupby(['passed','mapped_inside']).size())
    print(s.loc[s.scenario,['id','x','y','km2','mapped_inside','arc_40000_nm']].round(4).to_string(index=False))
if __name__=='__main__':
    for p in range(3):lookup(p)
    old_check()
