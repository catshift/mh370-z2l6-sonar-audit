"""Five-metre geometric replay on fresh and differently cropped GMRT grids. Slopes are coarser than the sampling."""
from global56 import *
from download56 import locations
def alt56(tag):
    with nc.Dataset(str(C56/(tag+'.body'))) as f:
        x,y=f['lon'][:].data,f['lat'][:].data[::-1]
        assert 'v4.5.1' in f.history
        return x,y,f['altitude'][:].filled(np.nan)[::-1].astype('f')
def sonar(x0,y0,R):
    u,v=data.scales(y0)
    a=np.arange(-R+2.5,R,5)
    lon=x0+a/u;lat=y0-a/v
    xx,yy=np.meshgrid(lon,lat)
    disk=G.inv(np.full_like(xx,x0),np.full_like(xx,y0),xx,yy)[2]<=1000
    keys=KEYS;cuts=[25,15,25,go_cut()]
    seen=[];low=[]
    with ExitStack() as stack:
        for k,cut in zip(keys,cuts):
            r=stack.enter_context(rio.open(data.tif(k)))
            echo,ok=data.strength(read_strip(r,lon,lat),k)
            seen.append(ok);low.append((echo<=cut)&ok)
    return lon,lat,disk,np.stack(seen),np.stack(low)
def check(tag,x,y,R=1000):
    lon,lat,disk,seen,lo=sonar(x,y,R)
    gx,gy,z=alt56(tag)
    with rio.open(DEPTH) as f:ga=windowed(f,lon,lat,20)
    a,b=relative(lon,lat)
    ix,iy,ew,sn=metric(lon,lat,gx,gy)
    dat=[]
    for args0 in [(*ga,150*a,150*b),(z,ix,iy,ew,sn)]:
        tests=[rays(*args0,c) for c in ANGLES]
        valid=np.logical_and.reduce([v[1] for v in tests])
        field=np.minimum.reduce([v[0] for v in tests])
        dat.append((field,valid))
    ok=disk&dat[0][1]&dat[1][1]
    weak=disk&(seen.sum(0)==1)&lo.any(0)
    one=(dat[0][0][1]>1)&dat[0][1]&disk
    two=(dat[1][0][1]>1)&dat[1][1]&disk
    m=weak&one&two
    if tag.startswith('Q'):
        earlier=package(tag,x,y)
        old=mask(earlier)[100:500,100:500]&disk
        assert np.array_equal(weak,earlier['weak'][100:500,100:500]&earlier['single'][100:500,100:500]&disk)
    else:old=np.zeros_like(m)
    def area5(v):return v.sum()*25e-6
    f=area5(disk)
    q=dict(tag=tag,x=x,y=y,km=f,arc=exact(x,y,6.096),visible=area5(disk&seen.any(0))/f,
           ga_valid=area5(dat[0][1]&disk)/f,valid=area5(ok)/f,weak=area5(weak),eligible=area5(weak&ok),
           minimum=area5(m),ga_max=area5(weak&one),gmrt_max=area5(weak&two),
           maximum=area5(weak&(one|~dat[0][1])&(two|~dat[1][1])),geom=area5(one&two),
           peak=distance_transform_edt(m).max()*5,previous=area5(old),overlap=area5(m&old),
           **{key:area5(m&v) for key,v in zip(KEYS,seen)})
    for j,h in enumerate(H):
        u=np.minimum(dat[0][0],dat[1][0])
        for k,obj in enumerate(Z):q[f'h{h}_z{obj}']=area5(weak&ok&(u[k]>j))
    np.savez_compressed(C56/(tag+'_detail.npz'),ok=ok,weak=weak,geo=one&two,main=m,disk=disk)
    return q
def run():
    ans=[];start=time.time()
    for i,(tag,x,y) in enumerate(locations()):
        ans.append(check(tag,x,y))
        if not i%8:print(tag,round(time.time()-start,2),flush=True)
    d=pd.DataFrame(ans)
    d['pass_filter']=(d.valid>=.80)&(d.visible>=.95)
    d.to_csv(P56/'validation.csv',index=False,float_format='%.8f')
    print(d.sort_values('minimum',ascending=False).head(15)[['tag','arc','visible','valid','ga_max','minimum','maximum','previous','overlap','Tow','AUV','Go']].round(4).to_string(index=False))
if __name__=='__main__':run()
