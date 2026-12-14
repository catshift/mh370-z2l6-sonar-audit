"""Hold recovery coordinates fixed. Replay clipping, change wind only, and change the assumed polar."""
from replay83 import *
sys.path.insert(0,str(P.parent/'phase68'))
origin=np.array([get('arc7_lon'),get('arc7_lat')])
def recovery():
    u,v,T=ncep(T1,rec,origin)
    return origin+45*rates(origin,vel(heading,.80*np.sqrt(A*T),u,v))
def level400(t,xy):
    import air
    data=air.full()
    from scipy.ndimage import map_coordinates
    return map_coordinates(data['height'][:,7],np.broadcast_arrays(t/3600-6,4*(data['y'][0]-xy[1]),4*(xy[0]-data['x'][0])),order=1)
def glidepath(mode,n=8,fixed_ld=None):
    ld=glide if fixed_ld is None else np.full_like(glide,fixed_ld)
    xy=recovery();elapsed=0.*glide
    dz=rec*30.48/n
    for i in range(n):
        t=T1+45+elapsed
        fl=rec*(1-(i+.5)/n)
        u,v,T=ncep(t,fl,xy)
        tas=123.5/np.sqrt((hp(fl)/1013.25)*(288.15/T))
        if mode in ('cap','wind','full'):
            import air
            z=fl*30.48
            if mode=='cap':z=np.maximum(z,level400(t,xy))
            w=air.sample(t,*xy,z)
            u,v=w['east'],w['north']
            if mode=='full':tas=123.5/np.sqrt(w['rho']/1.225)
        uv=vel(heading+delta,tas,u,v)
        dt=ld*dz/tas
        if i==0:first=uv.copy();firstdown=tas/ld
        xy=xy+rates(xy,uv)*dt
        elapsed+=dt.mean() if mode=='mean' else dt
    return xy,elapsed,first,firstdown
def run():
    ref=np.array([get('end_lon'),get('end_lat')])
    print('400 hPa ISA height',1/(2.25577e-5)*(1-(400/1013.25)**(1/5.25588)))
    out=[];memo={}
    for n in (8,64,128):
        for mode,ld in [('mean',None),('ncep',None),('cap',None),('wind',None),('full',None),('full',1/(2*np.sqrt(.024*.047)))]:
            if n>8 and mode=='mean':continue
            xy,dt,_,_=glidepath(mode,n,ld)
            memo[n,mode,ld]=xy
            d=distance(xy,ref)/1000
            # Upstream advances its weather time by average layer duration over the entire batch.
            if mode in ('mean','ncep'):assert max(d)<.25
            ctl=memo.get((n,'cap',None))
            out.append(pd.DataFrame(dict(rank=rank,mode=mode,n=n,ld=glide if ld is None else ld,limited=ld is not None,
                            clipped_layers=(hp(rec[:,None]*(1-(np.arange(n)[None,:]+.5)/n))>400).sum(axis=1),
                            seconds=dt,lon=xy[0],lat=xy[1],to_published_km=d,
                            to_cap_km=distance(xy,ctl)/1000 if ctl is not None else np.nan,
                            to_previous_m=distance(xy,memo[64,mode,ld]) if n==128 else np.nan)))
    z=pd.concat(out)
    z.to_csv(P/'glide.csv',index=False,float_format='%.9f')
    print(z.query("n==8 or n==128").groupby(['mode','limited','n']).to_published_km.agg(['min','max']).round(4))
    print(z.query("mode=='wind' and n==128").round(3).to_string(index=False))
    print(z.query("n==128").to_previous_m.max())
    assert z.query("n==128").to_previous_m.max()<100
if __name__=='__main__':run()
