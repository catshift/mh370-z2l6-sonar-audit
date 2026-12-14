"""Geographic integration over the whole master chart. Count all GA lattice samples, irrespective of GMRT tile limits."""
from locations106 import *
from scipy.ndimage import map_coordinates
def depth(f,x,y):
    a,b=crs.transform(x,y)
    t=f.transform
    i=np.floor((a-t.c)/t.a).astype(int);j=np.floor((b-t.f)/t.e).astype(int)
    ea,eb=i.min()-1,i.max()+2;pa,pb=j.min()-1,j.max()+2
    assert ea>=0 and eb<=f.width and pa>=0 and pb<=f.height
    z=f.read(1,window=Window(ea,pa,eb-ea,pb-pa))
    z[(z>=0)|(z<=-10000)]=np.nan
    ja=j-pa;ia=i-ea
    gy,gx=np.gradient(z)
    slope=np.degrees(np.arctan(np.hypot(gy[ja,ia],gx[ja,ia])/(150*np.cos(np.deg2rad(y)))))
    return np.isfinite(z[ja,ia]),slope
def layers2(x,y,fine,f):
    bath,s=depth(f,x,y)
    cap,chart,trace,ship=crosses(x,y)
    ix=old.rep.p.to_pixels(old.rep.cart(x,y),18)[:,::-1].T
    inside=map_coordinates(old.rep.ground(18)[1],ix,order=0,cval=0)&(y< -33.)
    boat=ship<=5.5
    out=dict(mosaic=fine,bathy=bath,slope_ok=np.isfinite(s),cap=cap,chart=chart,trace=trace,ship=boat,
             open18=(1.-fine)*(~chart)*(~boat))
    def model(slope,layer,b=boat):
        return 1.-old.residual(slope,fine,layer,b)
    s0=np.nan_to_num(s)
    out.update(closed=model(s0,cap),paper=model(s0,chart),drawn=model(s0,trace),
              ga=model(s0,False,False),withoutboat=model(s0,chart,False),flat=model(-300.,chart),
              missing10=model(np.where(np.isfinite(s),s,10.),chart),missing20=model(np.where(np.isfinite(s),s,20.),chart))
    for (c,r),m in old.chartmaps().items():
        if c==60 and r==1:continue
        out[f'paper{c}_{r}']=model(s0,np.where(inside,map_coordinates(m,ix,order=0,cval=0),cap))
    return out
def build(pitch,folder=C106):
    # pitch in units of 0.00005 degree. A 0.25 degree band contains integral bin counts.
    assert 5000%pitch==0
    step=pitch*.00005
    src=mesh(0,False);acc={};total=np.zeros(shape);ngrid=np.zeros(shape)
    f=dense.rio.open(next((R103/'phase2').glob("Southern*.tif")))
    report=[]
    for k in range(52):
        y1=-27.75-k*.25;y0=y1-.25
        near=(GY>y0-.25)&(GY<y1+.25)
        if not near.any():continue
        xmin,xmax=GX[near].min()-.3,GX[near].max()+.3
        left,right=int(np.floor(xmin/step)),int(np.ceil(xmax/step))
        xe=np.arange(left,right+1)*step;ye=y1-np.arange(5000//pitch+1)*step
        x=(xe[:-1]+xe[1:])*.5;y=(ye[:-1]+ye[1:])*.5
        a=aggregate(src,xe,ye)
        yy,xx=np.meshgrid(y,x,indexing='ij');xs,ys=xx.ravel(),yy.ravel()
        s,d=toSD(xs,ys)
        i=np.floor((s-se[0])*.5).astype(int);j=np.floor((d-de[0])*.5).astype(int)
        valid=(i>=0)&(i<len(S))&(j>=0)&(j<len(D))
        if not valid.any():continue
        assert valid.reshape(xx.shape)[:,[0,-1]].sum()==0
        if k==0:assert valid.reshape(xx.shape)[0].sum()==0
        if k==51:assert valid.reshape(xx.shape)[-1].sum()==0
        pos=i[valid]*len(D)+j[valid]
        x1,y2=xs[valid],ys[valid]
        w1,w2=dense.scales(y2)
        weight=w1*w2*(step/1000)**2
        def add(w):return np.bincount(pos,w,minlength=total.size).reshape(shape)
        total+=add(weight)
        ngrid+=add(np.ones(len(pos)))
        fine=(a['n']-a['ocean']-a['internal']).ravel()[valid]/float(pitch**2)
        assert np.all((fine>=0)&(fine<=1))
        t=layers2(x1,y2,fine,f)
        for name,v in t.items():acc[name]=acc.get(name,0.)+add(weight*v)
        report.append(dict(south=y0,n=len(pos),area=weight.sum(),visible=np.sum(weight*fine),samples=np.rint(fine.sum()*pitch**2)))
        if k%8==0:print(pitch,k,report[-1],flush=True)
    f.close()
    print('bin areas',np.quantile(total,[0,.001,.01,.5,.99,.999,1]),np.sum(total<11),flush=True)
    assert np.all(total>0)
    t={k:v/total for k,v in acc.items()}
    t.update(area=total,n=ngrid)
    np.savez_compressed(folder/f'full{pitch}.npz',**t)
    pd.DataFrame(report).to_csv(P106/f'strips{pitch}.csv',index=False,float_format='%.12g')
    return t
def evaluate(t,pitch):
    a=modelA(2)
    pools={'orig':pool(aligned()),'240':np.load(C104/'b240.npy'),'252':np.load(C104/'b252.npy')}
    df=[];stats=[]
    # Isolate one change. Keep original cell-centre 2018 / ship response on cells
    # without any old depth sample. Insert only the GA response in those cells.
    layers=dict(t);empty=~raw['has_bathy']
    with np.load(C106/'masks.npz') as orig:
        for label in ['pod_total_ind','paper','both','traced']:
            z=orig[label]
            layers[label+'_fill']=np.where(empty,z+(1.-z)*t['ga'],z)
            layers[label+'_flatfill']=np.where(empty,z+(1.-z)*.9*t['mosaic'],z)
    for name,m in layers.items():
        if name in ['mosaic','bathy','slope_ok','cap','chart','trace','ship','area','n','open18']:continue
        for lab,b in pools.items():
            r=summary(lab,a,b,podmap=m)
            _,p=condition(.75*a+.25*b,m)
            o=order(p).set_index(['i','j'])
            def location(i,j):return np.s_[5*i:5*i+5,5*j:5*j+5]
            w=location(r['win_i'],r['win_j'])
            u=.75*a[w]+.25*b[w]
            r.update(cover=t['mosaic'][w].mean(),ga150=t['bathy'][w].mean(),
                w18=t['chart'][w].mean(),shareA=.75*(a[w]*(1.-m[w])).sum()/(u*(1.-m[w])).sum())
            for label,i,j in sites()[-3:]:r[label+'_rank']=o.loc[(i,j),'rank']
            df.append(dict(layer=name,**r))
    for l,i,j in sites():
        w=location(i,j)
        stats.append(dict(id=l,area=t['area'][w].sum(),n=t['n'][w].sum(),old=raw['mosaic_frac'][w].mean(),
                 **{k:np.average(v[w],weights=t['area'][w]) for k,v in t.items() if k not in ['area','n'] and not k.startswith('paper')},
                 paper=np.average(t['paper'][w],weights=t['area'][w])))
    z=pd.DataFrame(df)
    z.to_csv(P106/f'full{pitch}.csv',index=False,float_format='%.12g')
    pd.DataFrame(stats).to_csv(P106/f'local{pitch}.csv',index=False,float_format='%.12g')
    print(z[z.layer.isin(['closed','paper','drawn','flat','missing20'])][['layer','case','prob_det','win_x','win_y','win_p','top10','orig10','sq01_rank','chart_rank','cover']].round(4).to_string(index=False))
    excess=(t['mosaic']*t['area']*(~raw['has_bathy'])).sum()
    metrics=[dict(pitch=pitch,n=t['n'].sum(),area=t['area'].sum(),min_area=t['area'].min(),max_area=t['area'].max(),
            visible=np.sum(t['mosaic']*t['area']),missing=excess,missing_cells=empty.sum(),missing_positive=np.sum(empty&(t['mosaic']>0)),
            missing_half=np.sum(empty&(t['mosaic']>.5)),missing_99=np.sum(empty&(t['mosaic']>.99)),
            no_pod=np.sum(empty&(pod==0)&(t['mosaic']>.5)),
            visible_nopod=np.sum(empty*(pod==0)*t['mosaic']*t['area']))]
    pd.DataFrame(metrics).to_csv(P106/f'area{pitch}.csv',index=False,float_format='%.12g')
    print(metrics,flush=True)
if __name__=='__main__':
    for pitch in [int(k) for k in sys.argv[1:] if k.isdigit()] or [100,50]:
        t=dict(np.load(C106/f'full{pitch}.npz')) if 'reuse' in sys.argv else build(pitch)
        evaluate(t,pitch)
