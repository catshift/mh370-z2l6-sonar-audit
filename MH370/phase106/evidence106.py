"""List omitted cells; independent sparse read of every original product. No run-length mask used in verification."""
from locations106 import *
def direct(f,x,y):
    m=f.transform
    i=np.floor((x-m.c)/m.a).astype('i4');j=np.floor((y-m.f)/m.e).astype('i4')
    ok=np.flatnonzero((i>=0)&(j>=0)&(i<f.width)&(j<f.height))
    z=np.zeros(len(x),bool)
    k=j[ok]//512*5000+i[ok]//512
    order=np.argsort(k);keys=k[order]
    for l,r in zip(np.r_[0,1+np.flatnonzero(np.diff(keys))],np.r_[1+np.flatnonzero(np.diff(keys)),len(ok)]):
        rows=ok[order[l:r]]
        if len(rows):
            t=f.read(1,window=dense.bx(f,int(keys[l]//5000),int(keys[l]%5000)))
            z[rows]=dense.usable(t[j[rows]%512,i[rows]%512])
    return z
def run():
    v=dict(np.load(C106/'full25.npz'))
    eligible=(~raw['has_bathy'])&(v['mosaic']>0)
    i,j=np.where(eligible)
    assert not raw['mosaic_frac'][eligible].any()
    df=pd.DataFrame(dict(i=i,j=j,s=S[i],d=D[j],x=GX[i,j],y=GY[i,j],area=v['area'][eligible],cover=v['mosaic'][eligible],
         pod=pod[eligible],p=published[eligible],depth=v['bathy'][eligible],traced=v['trace'][eligible],paper=v['chart'][eligible]))
    df['visible']=df.area*df.cover
    n=13
    offset=(np.arange(n)+.5)*2/n-1
    xx,yy=coords(S[i,None,None]+offset[None,:,None],D[j,None,None]+offset[None,None,:])
    has=[]
    for key in dense.fixedkeys:
        with dense.rio.open(dense.tif(key)) as f:
            m=direct(f,xx.ravel(),yy.ravel()).reshape(len(i),-1)
        has.append(m)
        df[key]=m.mean(axis=1)
    anymap=np.any(has,axis=0)
    df['direct']=anymap.mean(axis=1)
    df['middle']=anymap[:,n*n//2]
    df.to_csv(P106/'omitted.csv.gz',index=False,float_format='%.12g',compression=dict(method='gzip',mtime=0))
    a=df[df.pod==0]
    print('omitted',len(df),df.visible.sum(),'without another indicator',len(a),a.visible.sum())
    for cut in [.0,.5,.99]:
        b=a[a.cover>cut]
        print(cut,len(b),b.middle.sum(),(b.direct>0).sum(),(b.direct>.5).sum(),b.direct.mean(),b.p.sum())
    tab=[]
    for name,v0 in [('all',df),('zero',a)]:
        for south,u in v0.groupby(np.floor(-v0.y)):
            tab.append(dict(name=name,from_s=south,n=len(u),visible=u.visible.sum(),half=(u.cover>.5).sum(),
                over99=(u.cover>.99).sum(),confirmed=((u.cover>.5)&(u.direct>.5)).sum(),p=u.p.sum(),
                inner25=u.visible[abs(u.d)<=25].sum(),inner40=u.visible[abs(u.d)<=40].sum()))
    z=pd.DataFrame(tab);z.to_csv(P106/'by_latitude.csv',index=False,float_format='%.12g')
    print(z[z.name=='zero'].round(3).to_string(index=False))
    # Controls selected by the final uniform grid, not by any observed target mass.
    stats=[]
    for name,m in [('published',published),('area',v['area']/v['area'].sum())]:
        for layer in ('mosaic','bathy','slope_ok','cap','chart','trace','open18'):
            for has0,b in [('inside',raw['has_bathy']),('outside',~raw['has_bathy']),('total',np.ones(shape,bool))]:
                stats.append(dict(weight=name,layer=layer,region=has0,base=m[b].sum(),with_data=(m*v[layer])[b].sum()))
    pd.DataFrame(stats).to_csv(P106/'support.csv',index=False,float_format='%.12g')
if __name__=='__main__':run()
