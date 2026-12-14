"""Conservative intersection of overlapping-line hypotheses, both topographies and four headings."""
from pathlib import Path
import sys
P55=Path(__file__).resolve().parent
sys.path.insert(0,str(P55.parent/'phase54'))
from paired import *
CDIR=P55/'.cache';CDIR.mkdir(exist_ok=True)
ANGLES=(30,45,53,60)
def rays(z,ix,iy,ew,sn,heading):
    a=np.deg2rad(heading+90.)
    v=project(z,ix,iy,12.5*np.sin(a)/ew,-12.5*np.cos(a)/sn)
    small=v[:,2:].min((0,1))
    ok=(v[:,8,0]<255).all(0)
    return small,ok
def combine(g,m,x,y,angles=ANGLES):
    # min(all endpoints, both sides) is equivalent to min over 7 overlapping line pairs.
    z,ix,iy=g
    a,b=relative(x,y)
    gx,gy,z2=m
    ux,uy,ew,sn=metric(x,y,gx,gy)
    lo1=np.full((4,len(y),len(x)),255,'u1');lo2=lo1.copy()
    pair=np.ones(lo1.shape[1:],bool)
    count=np.zeros_like(pair,'u1')
    for c in angles:
        p,ok1=rays(z,ix,iy,150*a,150*b,c)
        q,ok2=rays(z2,ux,uy,ew,sn,c)
        lo1=np.minimum(p,lo1);lo2=np.minimum(q,lo2)
        pair&=ok1&ok2
        count+=((p[1]>=2)&(q[1]>=2)&ok1&ok2)
    return lo1,lo2,pair,count
def maps():
    x,y=lattice()
    inputs=(len(y),len(x))
    g=np.zeros((4,*inputs),'u1');m=g.copy()
    cover=np.zeros(inputs,'?');number=np.zeros(inputs,'u1')
    start=time.time()
    with rio.open(DEPTH) as f:
        for tag,sy,sx in tiles():
            u,v=x[sx],y[sy]
            d=windowed(f,u,v,22)
            p=combine(d,read_alt(tag),u,v)
            g[:,sy,sx],m[:,sy,sx],cover[sy,sx],number[sy,sx]=p
            print('geometry',tag,round(time.time()-start,2),flush=True)
    assert (number[cover]==4).sum()==(cover&(g[1]>=2)&(m[1]>=2)).sum()
    np.savez_compressed(CDIR/'geom.npz',ga=g,gmrt=m,valid=cover,directions=number)
def geometry():
    if not (CDIR/'geom.npz').exists():maps()
    return dict(np.load(CDIR/'geom.npz'))
def scans():
    t=geometry();z=grid()
    x,y=lattice()
    a=arc()
    valid=area(z['valid'])
    cover=area(t['valid'])
    enough=(valid>=.95*317*400)&(cover>=.8*317)
    scale=correction(y)[:,None]*.01/400
    single=z['dark']-z['multi_dark']
    main=t['valid']&(t['ga'][1]>=2)&(t['gmrt'][1]>=2)
    def disk(v):return (area(v)*scale).astype('f')
    v=disk(main*single)
    circles=dict(total=enough,box=enough&z['box'])
    for nm in (10,20,25):
        m=(abs(a)<=1.852*nm)&enough
        circles[f'b{nm}']=m;circles[f'b{nm}i']=m&(a<0);circles[f'b{nm}o']=m&(a>=0)
    summary=[];records=[];sweep=[];store={}
    lo=np.minimum(t['ga'],t['gmrt'])
    for idx,obj in enumerate(Z):
        for j,h in enumerate(H):
            qualifying=t['valid']&(lo[idx]>j)
            sd=qualifying*single
            active=np.where(sd>0)
            active_area=scale[active[0],0]
            for band,incl in [('full',np.ones_like(main)),('box',z['box']),('b10',abs(a)<18.52),('b10i',(a<0)&(a>=-18.52)),
                    ('b10o',(a>=0)&(a<18.52)),('b20',abs(a)<37.04),('b25',abs(a)<46.3)]:
                geom=qualifying&incl
                on=incl[active]
                sweep.append(dict(band=band,alt=h,obj=obj,centers=on.sum(),geometric=np.sum((z['valid']*geom)*scale),
                     all_low=np.sum((z['dark']*geom)*scale),single=np.sum(active_area*on*sd[active]),
                     observed=np.sum(z['valid']*incl*scale),both_terrain=np.sum(z['valid']*incl*t['valid']*scale)))
    tests=dict(single=disk(single),all_low=disk(main*z['dark']),geometry=disk(main*z['valid']),other=disk(main*z['multi']),
               multi=disk(z['multi']),eligible=disk(z['valid']),unknown=disk(single*(~t['valid'])),
               n53=disk((t['directions']>=3)&t['valid']),loose=disk(single*(t['directions']>=3)*t['valid']),
               high=disk(single*t['valid']*(lo[2]>2)),up=disk(single*t['valid']*(lo[1]>2)),
               ga=disk(single*t['valid']*(t['ga'][1]>=2)),gmrt=disk(single*t['valid']*(t['gmrt'][1]>=2)))
    for tag,k in circles.items():
        s=v[k]
        summary.append(dict(band=tag,n=k.sum(),positive=(s>0).sum(),sum01=(s>=.01).sum(),sum05=(s>=.05).sum(),sum10=(s>=.10).sum(),
                           maximum=s.max(),p999=np.quantile(s,.999)))
        b=np.where(k,v,-np.inf)
        for rank in range(1,11):
            i,j=np.unravel_index(b.argmax(),b.shape)
            if b[i,j]<=0:break
            if (i,j) not in store:
                dist=exact(x[j],y[i],6.096)
                close=min([(r,G.inv(x[j],y[i],p,q)[2]/1000) for r,p,q in load_sites() if r.startswith('C')],key=lambda v:v[1])
                store[i,j]=dict(i=i,j=j,x=x[j],y=y[i],km=v[i,j],terrain=cover[i,j]/317,arc=dist,arc0=exact(x[j],y[i],0.),
                    arc35=exact(x[j],y[i],10.668),ref=close[0],contact_km=close[1],box=z['box'][i,j],slope=z['slope_native'][i,j],depth=z['depth'][i,j],
                    **{key:q[i,j] for key,q in tests.items() if key!='n53'})
            records.append(dict(scope=tag,rank=rank,**store[i,j]))
            b0,b1=max(0,i-50),min(i+51,len(y));c0,c1=max(j-50,0),min(j+51,len(x))
            u,w=np.ogrid[b0:b1,c0:c1]
            b[b0:b1,c0:c1][(u-i)**2+(w-j)**2<50**2]=-np.inf
    out=pd.DataFrame(store.values()).sort_values(['km','x'],ascending=[False,True])
    out.insert(0,'tag',[f'Q{k:02d}' for k in range(1,len(out)+1)])
    order=pd.DataFrame(records).merge(out[['i','j','tag']],on=['i','j'])
    for key,d in [('regions',pd.DataFrame(sweep)),('centers',out),('ranking',order),('stats',pd.DataFrame(summary))]:
        d.to_csv(P55/(key+'.csv'),index=False,float_format='%.8f')
    print(order[order.scope.isin(['total','b10','box'])&(order['rank']<=6)][['scope','rank','tag','x','y','km','arc','up','high','multi','unknown']].round(4).to_string(index=False))
    np.savez_compressed(CDIR/'rank.npz',km=v,main=main,enough=enough)
if __name__=='__main__':scans()
