"""Robustness of the OI chart at the ten published targets and their 8 km neighborhoods."""
from ranking import *
def run():
    g=df74();idx=pd.read_csv(P74/'ten.csv').rowid.to_numpy()
    match=neighbors(g,idx)
    xy=rep.cart(g.lon.values[idx],g.lat.values[idx])
    z,clip=rep.ground(18)
    src=mesh(0,False)
    counts=[];diag=[];o=[]
    for j,i in enumerate(idx):
        r=g.iloc[i]
        vv=g.iloc[np.flatnonzero(match[j])]
        n=r.band;t=data(n)
        assert len(vv)==9 and vv.band.nunique()==1
        assert vv.key.max()-vv.key.min()==20002
        x0=85+.055*(r.key%10000);y0=-39+.045*(r.key//10000)
        for name,w,keys in [('cell',0,[r.key]),('box',1,vv.key.to_numpy())]:
            xa=np.array([x0-w*.055,x0+(1+w)*.055])
            ya=np.array([y0+(1+w)*.045,y0-w*.045])
            f=aggregate(src,xa,ya)
            nominal=K*np.diff(xa)[0]*R*np.diff(np.sin(np.deg2rad(ya[::-1])))[0]
            A=f['A'].item()
            have=A-f['ocean_area'].item()-f['internal_area'].item()
            take=np.isin(t['key'],keys)
            x=t['lon'][take];y=t['lat'][take];a=t['area'][take].astype(float)
            sample=rep.cart(x,y)
            d=setup()[0].query(xyz(x.astype(float),y.astype(float)))[0]
            # Radius to any one fix, not to inter-fix lines.
            rec=dict(rank=j+1,group=name,band=n,x=r.lon,y=r.lat,west=xa[0],east=xa[1],south=ya[-1],north=ya[0],
                samples=len(a),area=a.sum(),nominal=nominal,full5m=have,charted=100*have/A if A else 0.,
                internal=f['internal_area'].item(),mosaic=a@t['coarse'][take]*100/a.sum(),
                native=a@t['fine'][take]*100/a.sum(),closed=a@t['cap'][take]*100/a.sum(),
                traced=a@t['traced'][take]*100/a.sum(),minship=sep(d.min()),center_ship=sep(setup()[0].query(xyz(r.lon,r.lat))[0]))
            inside=t['inside'][take]
            if inside.all():
                rec['u18']=a@t['green'][take]*100/a.sum()
                # for all shifts of norm <= k km, bound fraction using the distance to opposite pixel centers
                # and an extra whole image-pixel diagonal. Also evaluate translations in 16 fixed directions.
                yv,xv=np.gradient(z,axis=(0,1))
                diagmax=(np.linalg.norm(yv,axis=2)+np.linalg.norm(xv,axis=2)).max()
                uv=rep.p.to_pixels(sample,18)
                for (color,closing),fg in chartmaps().items():
                    m1=cKDTree(z[fg&clip]);m0=cKDTree(z[~fg&clip])
                    plus=m1.query(sample)[0];minus=m0.query(sample)[0]
                    edge=cKDTree(z[~clip]).query(sample)[0]
                    v=m1.query(xy[j])[0]-m0.query(xy[j])[0]
                    item=dict(rank=j+1,group=name,color=color,closing=closing,centre=v,nearest=plus.min(),
                       far=plus.max(),frame_min=edge.min(),pad=diagmax)
                    for rad in (0,1,2,3,5):
                        th=np.arange(16)*np.pi/8 if rad else np.zeros(1)
                        delta=np.c_[np.cos(th),np.sin(th)]*rad
                        pos=rep.p.to_pixels(sample[:,None,:]+delta[None],18)
                        arr=map_coordinates(fg,pos[...,::-1].reshape(-1,2).T,order=0,cval=0).reshape(len(a),-1)
                        frac=(a@arr)*100/a.sum()
                        diag.append(dict(**item,radius=rad,minimum=frac.min(),maximum=frac.max(),
                           lower=100*(a@((minus>rad+diagmax)&(edge>rad+diagmax)))/a.sum(),
                           upper=100*(a@((plus<=rad+diagmax)|(edge<=rad+diagmax)))/a.sum()))
            counts.append(rec)
    a=pd.DataFrame(counts);v=pd.DataFrame(diag)
    a.to_csv(P74/'detail.csv',index=False,float_format='%.8f')
    v.to_csv(P74/'alignment.csv',index=False,float_format='%.8f')
    print(a.query("group=='cell'")[['rank','area','charted','internal','mosaic','native','closed','traced','u18','minship']].round(3).to_string(index=False))
    print(v.query("group=='cell'&radius==3").groupby('rank').agg({'centre':'min','nearest':'min','maximum':'max','upper':'max','frame_min':'min'}).round(3))
if __name__=='__main__':run()
