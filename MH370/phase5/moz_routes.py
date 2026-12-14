"""Recover the routes of all coastal hits and full-precision starts for a final regional replay."""
from africa import *
from moz_fields import BOX
SPLITS={'daghatane':599,'paluma':661}
def entry(e,south,key,outcome,dest):
    assert len(outcome)==N
    active=outcome[:,2]>599+T0+1.e-9
    p=initial(south,key)[active]
    q=outcome[active]
    z,_=run_to(e,p,key,end=599)
    assert (z[:,3]==0).all()
    p[:,:3]=z[:,:3];p[:,3:10]=flow(.012) if CASES[key][-1]!=0 else p[0,3:10]
    for j,(site,day) in enumerate(SPLITS.items()):
        if j:
            active=q[:,2]>day+T0+1.e-9
            p=p[active];q=q[active]
            z,_=e.positions(p,day-599,h=.25,seed=SEED+391,skip=599*4)
            assert (z[:,3]==0).all()
            p[:,:3]=z[:,:3]
        x,y=p[:,:2].T
        w,s,r,t=BOX
        keep=(x>w+.4)&(x<r-.4)&(y>s+.4)&(y<t-.4)
        data=np.column_stack((p[keep,-1],p[keep,:2],q[keep,:4]))
        yield site,data
def crossings(h,z,lon):
    # Use 6-hourly positions, holding stopped values only to supply a final partially completed step.
    x,y=h[:,:,0].astype('d'),h[:,:,1].astype('d')
    x=np.where(np.isnan(x),z[None,:,0],x);y=np.where(np.isnan(y),z[None,:,1],y)
    down=(x[:-1]>=lon)&(x[1:]<lon)
    assert down.any(axis=0).all()
    out=[];idx=np.arange(len(z))
    for pos in [down.argmax(axis=0),len(down)-1-down[::-1].argmax(axis=0)]:
        f=(x[pos,idx]-lon)/(x[pos,idx]-x[pos+1,idx])
        yy=y[pos,idx]+(y[pos+1,idx]-y[pos,idx])*f
        out.append(yy)
        out.append(T0+pos*.25+f*np.minimum(.25,z[:,2]-T0-pos*.25))
    return np.column_stack([*out,down.sum(axis=0)])
def transit(e,south,key,outcome,centers=None):
    p=initial(south,key)
    rows=[]
    for site,day in DEADLINES.items():
        center=SITES[site][:2] if centers is None else centers[site]
        dist=hav(outcome[:,0],outcome[:,1],*center)
        success=(outcome[:,3]>0)&(outcome[:,2]<day)&(dist<=100)
        ix=np.flatnonzero(success)
        for j in range(0,len(ix),900):
            v=ix[j:j+900]
            z,h=run_to(e,p[v],key,history=1)
            assert np.allclose(z[:,:4],outcome[v],rtol=0,atol=1.e-9)
            row=pd.DataFrame(dict(site=site,south=south,variant=key,index=v,day=z[:,2],lon=z[:,0],lat=z[:,1],
                                  code=z[:,3].astype(int),distance_km=dist[v],lag=day-z[:,2],release_x=p[v,0],release_y=p[v,1]))
            for lon in [55,49,47.25,43,40,37]:
                if lon<=z[:,0].max():continue
                tag=str(lon).replace('.','p')
                measures=crossings(h,z,lon)
                for i,label in enumerate(('lat','day','last_lat','last_day','west_passes')):
                    row[label+'_'+tag]=measures[:,i]
            row['route']=np.where(row.lat_47p25>-20,'N','S')
            row['last_route']=np.where(row.last_lat_47p25>-20,'N','S')
            rows.append(row)
    return rows
def run(entries=True):
    e=Engine('full',jobs=8 if entries else 3);out=[];tm=time.time()
    root=CACHE/'moz_routes';root.mkdir(exist_ok=True)
    for key in CASES:
        for south in range(26,41):
            z=np.load(CACHE/'africa'/f'{key}_{south}_{N}.npz')['z']
            if entries:
                path=root/f'entries_{key}_{south}.npz'
                if path.exists():continue
                tables=dict(entry(e,south,key,z,root))
                np.savez_compressed(path.with_suffix('.tmp.npz'),**tables)
                path.with_suffix('.tmp.npz').replace(path)
            else:out.extend(transit(e,south,key,z))
        print(key,round(time.time()-tm,1),flush=True)
    if not entries:
        f=pd.concat(out,ignore_index=True);k=f[f.distance_km<=25]
        assert len(k[k.site=='daghatane'])==4543 and len(k[k.site=='paluma'])==6806
        f.to_csv(HOME/'moz_crossings.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
        print(k.groupby(['site','route']).agg(n=('south','size'),day=('day','median'),passing=('day_47p25','median')).to_string())
if __name__=='__main__':run('routes' not in sys.argv)
