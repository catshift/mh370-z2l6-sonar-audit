"""Measure buffer sensitivity on independent native image grids, at pixel centres."""
from pathlib import Path
import sys
P102=Path(__file__).resolve().parent
sys.path.insert(0,str(P102.parent/'phase101'))
from ledger101 import *
from pyproj import Geod
geod=Geod(ellps='WGS84')
def groups():
    d=samples()
    v=d[(d.value==243)&(d.foot>=9)].copy()
    v['s'],v['c']=sc(v.x.to_numpy(),v.y.to_numpy())
    v['z6']=1000*(v.c-centre(v.s,'plan'))
    v['z2']=v.z6+3200
    ref=pd.read_csv(ROOT/'phase85'/'lookup.csv')
    w=v.c-centre(v.s);ds=abs(v.s.to_numpy()[:,None]-ref.s.values)
    v['label']=np.select([v.s< -35,abs(w+3.2)<1.1,v.s>125,v.s>52],['SW','Z2','A130','A53'],
                         default=np.array([f'S{i+1}' for i in ds.argmin(1)]))
    assert ((v.label.str.startswith('S')&(v.label!='SW'))==((ds.min(1)<=2.5)&(abs(w)<=1.1))).all()
    return v
def border(f,sup,e,n,outside,cut):
    # Include every non-empty tile within the window plus a 1-cell halo.
    # A valid cell nearest to an outside point must be on the boundary or next to it.
    # Collect both sides. Adjacent block revisits are de-duplicated below.
    a=f.transform
    jj,ii=np.where(sup>0)
    ex,ny=proj(a.c+(512*ii+256)*a.a,a.f+(512*jj+256)*a.e)
    close=np.hypot(ex-e,ny-n)<cut+3.
    tiles=[]
    for j,i in zip(jj[close],ii[close]):
        u=i*512+np.arange(-2,514)
        w=j*512+np.arange(-2,514)
        m=ga.readij(f,u,w).astype('u1')
        assert m[2:514,2:514].sum()==sup[j,i]
        ring=(cv2.dilate(m,np.ones((3,3),'u1'))!=cv2.erode(m,np.ones((3,3),'u1')))&(m==int(not outside))
        y,x=np.where(ring[1:-1,1:-1])
        if len(x):tiles.append(np.column_stack((u[x+1],w[y+1])))
    if not tiles:return None
    q=np.unique(np.vstack(tiles),axis=0)
    x=a.c+(q[:,0]+.5)*a.a;y=a.f+(q[:,1]+.5)*a.e
    return x,y
def ranges(f,sup,x,y,outside):
    u,v=proj(x,y);e,n=u.mean(),v.mean()
    radius=np.hypot(u-e,v-n).max()
    assert radius<6
    # Return null if at least 15 km away. No extrapolation beyond this bound.
    got=border(f,sup,e,n,outside,15.1+radius)
    if got is None:return np.full(len(x),np.inf)
    a,b=got;h,j=proj(a,b)
    tree=cKDTree(np.column_stack([h,j]))
    dist,ix=tree.query(np.column_stack([u,v]),k=min(6,len(a)))
    ix=ix.reshape(len(x),-1)
    q,w,i,k=np.broadcast_arrays(x[:,None],y[:,None],a[ix],b[ix])
    d=geod.inv(q,w,i,k)[2].min(axis=1)
    return np.where(d<=15000.,d,np.inf)
def run():
    p=groups()
    sup={k:np.load(ROOT/'phase6'/('blocks_'+k+'.npz'))['support'] for k in ['AUV','Tow','DHJ']}
    rows=[];sweep=[]
    with ga.ExitStack() as st:
        fs=ga.mask_sources(st)
        for name,h in p.groupby('label'):
            if name=='SW':continue
            x=h.x.values;y=h.y.values
            inside=(h.alt>0).all()
            assert inside or not h.alt.any()
            options=['AUV'] if inside else ['AUV','DHJ','Tow']
            points=[]
            for k in options:
                assert (core.ga.at(fs[k],x,y)==int(inside)).all()
                points.append(ranges(fs[k],sup[k],x,y,inside))
            a=np.stack(points)
            for k,z in zip(options+['nearest'],points+[a.min(0)]):
                r=dict(group=name,sensor=k,inside=inside,pixels=len(h),area=h.a.sum(),xmin=x.min(),xmax=x.max(),ymin=y.min(),ymax=y.max(),
                     s1=h.s.min(),s2=h.s.max(),z6min=h.z6.min(),z6max=h.z6.max(),z2min=h.z2.min(),z2max=h.z2.max(),
                     min_m=z.min(),p05=np.sort(z)[len(z)//20],median=np.sort(z)[len(z)//2],max_m=z.max(),censored=(z>15000).sum())
                rows.append(r)
                for d in (25,50,100,200,250,450,500,1000,2000,5000,10000):
                    sweep.append(dict(group=name,sensor=k,inside=inside,distance=d,n=len(z),within=(z<=d).sum(),km2=h.a[z<=d].sum()))
            print(name,len(h),round(h.a.sum(),5),'min m',options,np.round(a.min(1),1),'nearest p50',round(np.median(a.min(0)),1),flush=True)
    v=pd.DataFrame(rows)
    v.replace([np.inf,-np.inf],np.nan).to_csv(P102/'margins.csv',index=False,float_format='%.12g')
    pd.DataFrame(sweep).to_csv(P102/'sensitivity.csv',index=False,float_format='%.12g')
    print(v[v.sensor=='nearest'][['group','area','z6min','z6max','z2min','z2max','min_m','p05','median','max_m','censored']].round(3).to_string(index=False))
if __name__=='__main__':run()
