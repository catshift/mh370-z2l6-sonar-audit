"""Colour contrast at pre-existing fine-grid voids, excluding one inspected centre for group tests."""
from register77 import *
from scipy.ndimage import gaussian_filter,binary_dilation,label
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist
def frames():
    r,g,b=pic().transpose(2,0,1)
    grey=(r+g+b)/3
    # Large annotation strokes: red, orange, yellow, violet; no cutting the data colors by hand.
    seed=((r>172)&(g<131)&(b<110))|((r>204)&(g>183)&(b<118))|((r>104)&(b>145)&(g<61))
    cc,_=label(seed,structure=np.ones((3,3)))
    markup=seed&(np.bincount(cc.ravel())[cc]>200)
    # Deliberately exclude white, black and the frame around the figures; also test without exclusions.
    mask=binary_dilation(markup,iterations=2)|(grey>218)|(grey<32)
    return {'blue':b-r,'distinct':np.minimum(b-g,b-r),'yellow':np.minimum(r,g)-b,'green':g-np.maximum(r,b),
      'purple':np.minimum(b,r)-g,'color':np.maximum.reduce([r,g,b])-np.minimum.reduce([r,g,b]),'light':grey,'mask':mask.astype(float)}
def points77():
    q=pd.read_csv(ROOT/'phase6'/'voids_0_8.csv')
    t=pd.read_csv(ROOT/'phase6'/'void_audit.csv')
    q=q.merge(t[['id','limiting','native_clear_m','slope_deg','Go_ring']],how='left',on='id')
    q['group']=np.select([q.id=='B0013',q.native_clear_m.notna(),q.rad_m>=50,q.rad_m>=25],['inspected','other39','50','25'],'small')
    assert sum(q.group=='other39')==39
    q['u'],q['v']=uv(q.x,q.y)
    return q
def offsets(near=4,far=12):
    a,b=np.mgrid[-far:far+1,-far:far+1]
    keep=(a**2+b**2<=far**2)&(a**2+b**2>=near**2)
    return a[keep],b[keep]
def bootstrap(xy,d,seed=5466):
    # Components built with a 20-pixel link. Cluster bootstrap descriptive only.
    n,i=connected_components(cdist(xy,xy)<20,directed=False)
    rng=np.random.default_rng(seed)
    choice=rng.integers(0,n,(5000,n))
    r=np.bincount(i,d)[choice].sum(axis=1)/np.bincount(i)[choice].sum(axis=1)
    return n,*np.percentile(r,[2.5,97.5])
def controls():
    p=points77()
    x=p.u.to_numpy();y=p.v.to_numpy()
    a=frames()
    stats=[];lags=[]
    clean=sample(a['mask'],x,y)<.25
    p['keep']=clean
    dx,dy=offsets()
    x1=x[:,None]+dx;y1=y[:,None]+dy
    ref=sample(a['mask'],x1,y1)<.25
    for color,v in a.items():
        if color=='mask':continue
        for sigma in (0,1):
            im=gaussian_filter(v,sigma)
            center=sample(im,x,y);panel=sample(im,x1,y1)
            with np.errstate(invalid='ignore',divide='ignore'):
                avg=(panel*ref).sum(axis=1)/ref.sum(axis=1)
                rank=(((panel<center[:,None])&ref).sum(axis=1)+.5*((panel==center[:,None])&ref).sum(axis=1))/ref.sum(axis=1)
            col=color+str(sigma)
            p[col]=center;p[col+'_ctrl']=avg;p[col+'_rank']=rank
            for group in ('inspected','other39','50','25','small','Go','other','steep','gentle'):
                g=(p.group==group).to_numpy()
                if group in ['Go','other','steep','gentle']:
                    g=(p.group=='other39').to_numpy()&{'Go':p.limiting=='Go','other':p.limiting!='Go','steep':p.slope_deg>=10,'gentle':p.slope_deg<10}[group].to_numpy()
                for rule in ('all','mask'):
                    use=g if rule=='all' else g&clean&(ref.sum(1)>70)
                    if use.sum()==0:continue
                    control=panel.mean(axis=1) if rule=='all' else avg
                    contrast=center[use]-control[use]
                    stat=dict(color=color,sigma=sigma,group=group,rule=rule,n=use.sum(),actual=center[use].mean(),
                         reference=control[use].mean(),delta=contrast.mean(),median=np.median(contrast),win=(contrast>0).sum(),
                         percentile=rank[use].mean() if rule=='mask' else (panel[use]<center[use,None]).mean(),
                         above60=np.mean(center[use]>60),ctrl60=((panel[use]>60)&ref[use]).sum()/ref[use].sum() if rule=='mask' else (panel[use]>60).mean())
                    if group in ('other39','50','25','Go','other') and color in ('blue','distinct','color'):
                        stat['clusters'],stat['lo'],stat['hi']=bootstrap(np.c_[x[use],y[use]],contrast)
                    stats.append(stat)
            if color in ('distinct','blue','color'):
                for group in ('other39','50','25','small'):
                    g=(p.group==group).to_numpy()
                    # All targets receive exactly the same offset. No alignment updates from these peaks.
                    dx0,dy0=offsets(0,12)
                    shift=sample(im,x[g,None]+dx0,y[g,None]+dy0).mean(axis=0)
                    lags.append(pd.DataFrame(dict(group=group,color=color,sigma=sigma,dx=dx0,dy=dy0,mean=shift)))
    p.to_csv(P77/'colors.csv.gz',index=False,float_format='%.6f',compression={'method':'gzip','mtime':0})
    z=pd.DataFrame(stats)
    z.to_csv(P77/'contrasts.csv',index=False,float_format='%.7f')
    h=pd.concat(lags,ignore_index=True)
    h.to_csv(P77/'offsets.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    print(z.query("color=='blue' & sigma==0")[['group','rule','n','actual','reference','delta','median','win','percentile','clusters','lo','hi']].round(2).to_string(index=False))
    print(h[h.color=='blue'].sort_values('mean').groupby(['sigma','group']).tail(1).round(1).to_string(index=False))
    print(p[p.group.isin(['inspected','other39'])][['id','limiting','u','v','keep','blue0','blue0_ctrl','blue0_rank','yellow0','purple0']].round(1).to_string(index=False))
if __name__=='__main__':controls()
