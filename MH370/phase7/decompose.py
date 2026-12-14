"""Swap a height-gradient component between ocean products, leaving the velocity residual intact.
This diagnostic cannot separate all physical processes in the residual.
"""
from geostrophy import hydro,data
from exchange import *
from scipy.ndimage import gaussian_filter
from scipy.interpolate import interp1d
from pyproj import Geod
VERS=['15','16','20','23']
GEOD=Geod(ellps='WGS84')
TARGETS=['east1','west1a','west1b','G1887','G1942','G2009','G2136','G2143','G2333']
STORE=CACHE/'components';STORE.mkdir(exist_ok=True)
def make_parts(ver,sigma):
    t0,y0,x0,gp=data('all')
    if ver=='20':
        raw=engine('march')
        t,y,x=expand(raw.water,raw.w)
        z=raw.water.astype(float)*SCALE
    else:t,y,x,z=bran_load(ver)
    with Dataset(legacy.path(ver,'eta_t')) as f:
        eta=f['eta_t'];d,a,b=eta.dimensions
        te=time_axis(f[d]);X=np.asarray(f[b][:]);Y=np.asarray(f[a][:])
        field=eta[:].filled(np.nan)
    assert np.isfinite(field).all()
    assert np.allclose(x,X+.05,atol=.00002) and np.allclose(y,Y+.05,atol=.00002)
    assert np.array_equal(te[-len(t):],t)
    J=np.flatnonzero((y>-42.01)&(y<-28.99))
    I=np.flatnonzero((x>83.99)&(x<100.01))
    assert np.allclose(y[J],y0) and np.allclose(x[I],x0)
    assert np.allclose(np.diff(x),.1,atol=1e-5) and np.allclose(np.diff(y),.1,atol=1e-5)
    if sigma:field=gaussian_filter(field.astype('d'),[0,sigma,sigma])
    # Heights at tracer centres are half a cell southwest of B-grid velocities.
    def corner(dx,dy):return field[-len(t):,J[:,None]+dy,I[None,:]+dx]
    sw,se,nw,ne=corner(0,0),corner(1,0),corner(0,1),corner(1,1)
    xx=np.full_like(y0,92.)
    dx=GEOD.inv(xx-.05,y0,xx+.05,y0)[2]/1000
    dy=GEOD.inv(xx,y0-.05,xx,y0+.05)[2]/1000
    h=np.stack([.5*(se-sw+ne-nw)/dx[:,None],.5*(nw-sw+ne-se)/dy[:,None]],axis=-1)
    geo=hydro(h,y0[:,None])
    def interp(value):return interp1d(t,value,axis=0)(np.maximum(t0,t[0]))
    g=interp(geo)
    full=interp(z[:,J[:,None],I[None,:],:])
    assert full.shape==g.shape==gp.shape
    return full,g,full-g
def parts(sigma=0):
    axes=data('all')
    full={};g={'obs':axes[3]};r={'none':np.zeros_like(axes[3])}
    for ver in VERS:full[ver],g[ver],r[ver]=make_parts(ver,sigma)
    return axes[:3],full,g,r
def run_scenarios(sigma=0,n=30000,seed=61035):
    basis,full,grad,res=parts(sigma)
    sites=pd.read_csv(ROOT/'targets.csv')
    sites=sites[sites.site.isin(TARGETS)]
    assert len(sites)==len(TARGETS)
    e0=engine('march',jobs=5)
    z=[];kin=[];t=time.perf_counter()
    for name,G in grad.items():
        for kind,R in res.items():
            if sigma and (name!='obs' and name!=kind and kind!='none'):continue
            tag=STORE/f'{name}_{kind}-{sigma}-{n}-{seed}.csv'
            if name==kind:assert np.max(abs(G+R-full[name]))<1.e-7
            e=mesh(*basis,G+R,e0)
            k0=tag.with_name(tag.stem+'-v.csv')
            if tag.is_file() and k0.is_file():
                z.append(pd.read_csv(tag));kin.append(pd.read_csv(k0));continue
            rows=[];samples=[]
            for p in sites.itertuples():
                mdata=dict(site=p.site,height=name,rest=kind,sigma=sigma)
                times=np.arange(16.)
                vel=e.velocity(params(p.lon,p.lat,times,'current'))
                for u,(east,north) in enumerate(vel):samples.append(dict(**mdata,day=u,east=east,north=north))
                for m in MAIN:
                    u=run(e,np.full(n,p.lon),np.full(n,p.lat),m,seed=seed,start_key=p.id*n)
                    b=arrivals(u,n,True).iloc[0].to_dict()
                    rows.append(dict(**mdata,model=m,n=n,seed=seed,mean_x=u[:,0].mean(),mean_y=u[:,1].mean(),**b))
            a=pd.DataFrame(rows);b=pd.DataFrame(samples)
            z.append(a);kin.append(b)
            a.to_csv(tag,index=False,float_format='%.10g')
            b.to_csv(k0,index=False,float_format='%.10g')
            print('component',sigma,name,kind,round(time.perf_counter()-t,2),flush=True)
    return pd.concat(z,ignore_index=True),pd.concat(kin,ignore_index=True)
def main():
    a,b=zip(*(run_scenarios(s) for s in (0,1.5)))
    for rows,key in [(a,'component_rates'),(b,'component_velocity')]:
        d=pd.concat(rows,ignore_index=True)
        d.to_csv(ROOT/(key+'.csv.gz'),index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    q=pd.concat(a,ignore_index=True).groupby(['sigma','site','height','rest'],as_index=False)[['n','f1','f2','f3','f4','f4_r5_5']].sum()
    q.to_csv(ROOT/'component_total.csv',index=False)
    for sigma in [0,1.5]:
        print(q.query('site=="east1" and sigma==@sigma').pivot(index='height',columns='rest',values='f4'))
if __name__=='__main__':main()
