"""Points in the frozen 243 core polygons: project all native centres to 2015 and compare rigid translations."""
from register86 import *
from rasterio.features import rasterize
import json
def cores():
    d=pd.read_csv(ROOT/'phase82'/'index.csv')
    features=json.loads((ROOT/'phase82'/'panels.geojson').read_text(encoding='utf8'))['features']
    results=[]
    with rio.open(ga.tif('Go')) as f:
        a=f.transform
        for z in d.itertuples():
            l=z.first_col;t=z.first_row
            box=rio.windows.Window(l,t,z.last_col-l+1,z.last_row-t+1)
            item=next(u for u in features if u['properties']['id']==z.id)
            m=rasterize([item['geometry']],out_shape=(int(box.height),int(box.width)),transform=f.window_transform(box))
            i,j=np.where(m==1)
            assert len(j)==z.pixels
            e,n=UTM(a.c+a.a*(l+j+.5),a.f+a.e*(t+i+.5))
            results.append((z,e,n))
    return results
def params(f):return [f.scale,f.u,f.v,f.angle]
def sample86(page,fit,counts,picks=False):
    rect=pic(page).mean(2)
    rows=[];active=[]
    for z,e,n in counts:
        x,y=uvp(page,e,n,params(fit))
        j=np.rint(x).astype(int);i=np.rint(y).astype(int)
        keep=(i>=0)&(i<rect.shape[0])&(j>=0)&(j<rect.shape[1])
        val=rect[i[keep],j[keep]]
        i,j=i[keep],j[keep]
        if len(i):
            pairs,w=np.unique(np.c_[i,j],axis=0,return_counts=True)
            active.append((z,pairs,w))
        rows.append(dict(page=page,fold=fit.fold,rotate=fit.rotate,id=z.id,block=z.block,pair=z.pair,x=x.mean(),y=y.mean(),
               frac=keep.mean(),n=len(i),bins=len(np.unique(i*rect.shape[1]+j)),
               grey=val.mean() if len(i) else np.nan,b185=(val>=185).mean() if len(i) else np.nan,
               b210=(val>=210).mean() if len(i) else np.nan,b230=(val>=230).mean() if len(i) else np.nan))
    return pd.DataFrame(rows),active
def shift(page,fit,t):
    rect=pic(page).mean(2)
    # Only compare whole-shape translations. No wrapping or partial crops. Exclude labelled points only by moving the same mask.
    y0=min(a[:,0].min() for z,a,w in t);x0=min(a[:,1].min() for z,a,w in t)
    y1=max(a[:,0].max() for z,a,w in t);x1=max(a[:,1].max() for z,a,w in t)
    def kernel(zs):
        k=np.zeros((y1-y0+1,x1-x0+1),'f')
        for z,a,w in zs:k[a[:,0]-y0,a[:,1]-x0]+=w
        return k/k.sum()
    def match(img,k):return cv2.matchTemplate(img.astype('f'),k,cv2.TM_CCORR)
    k=kernel(t)
    raw=match(rect,k)
    a=match(rect>=185,k)
    b=match(rect>=210,k)
    allbins=sorted(set(z.block for z,_,_ in t))
    weakest=np.minimum.reduce([match(rect,kernel([row for row in t if row[0].block==j])) for j in allbins])
    dy,dx=np.mgrid[:len(raw),:raw.shape[1]]
    offset=np.hypot(dy-y0,dx-x0)*fit.scale
    out=[]
    for var,w in [('grey',raw),('bright185',a),('bright210',b),('min_group',weakest)]:
        for radius in [0.,1000.,3000.]:
            keep=offset>radius
            values=w[keep]
            v=w[y0,x0]
            imax=np.unravel_index(w.argmax(),w.shape)
            out.append(dict(page=page,groups='-'.join(map(str,allbins)),var=var,min_m=radius,observed=v,
                    n=keep.sum(),mean=values.mean(),p95=np.percentile(values,95),best=values.max(),
                    reached=np.sum(values>=v-.00001),best_dx=imax[1]-x0,best_dy=imax[0]-y0))
    return out
def run():
    t=cores();rows=[];out=[]
    for f in pd.read_csv(P86/'fit.csv').itertuples():
        d,m=sample86(f.page,f,t)
        rows.append(d)
        if f.fold==-1 and not f.rotate:
            print(d[d.frac>0][['page','id','block','x','y','frac','bins','grey','b185','b210']].round(2).to_string(index=False))
            out.extend(shift(f.page,f,m))
    pd.concat(rows).to_csv(P86/'matches.csv',index=False,float_format='%.8f')
    z=pd.DataFrame(out)
    print(z.query('min_m==1000').round(3).to_string(index=False))
    z.to_csv(P86/'shift.csv',index=False,float_format='%.7f')
if __name__=='__main__':run()
