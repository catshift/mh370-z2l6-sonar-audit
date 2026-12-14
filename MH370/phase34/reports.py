"""Registered 2018 chart pixels, independent KML envelopes, traced polygons and finite-error controls."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'phase33'),str(HERE.parent/'phase15')]
import mask as m
import progress as p
import pandas as pd,numpy as np
import shapely as sh
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt, map_coordinates
from functools import lru_cache
CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
MARGIN=14
@lru_cache()
def common():
    with np.load(m.CACHE/'common.npz') as b:return dict(b)
def cart(lon,lat):
    return np.column_stack(p.base.xy(lon,lat))
@lru_cache()
def ground(n):
    j,i=np.indices(p.pic(n).shape[:2])
    pos=p.to_ground(np.dstack((i,j)),n)
    margin=(i>=MARGIN)&(i<i.shape[1]-MARGIN)&(j>=MARGIN)&(j<i.shape[0]-MARGIN)
    return pos,margin
@lru_cache()
def compare_pts():
    v=pd.read_csv(m.HERE/'controls.csv')[['id','x','y','km2']].copy()
    g=pd.read_csv(HERE.parent/'phase15'/'geological.csv').query('baseline')
    for pt in g.itertuples():v.loc[len(v)]=[pt.tag,pt.lon,pt.lat,0.]
    for pt in pd.read_csv(HERE.parent/'phase30'/'pair.csv').itertuples():v.loc[len(v)]=[pt.scenario,pt.lon,-pt.south,0.]
    v.loc[len(v)]=['Pinho_C',92.632,-35.707,0.]
    v.loc[len(v)]=['CSIRO',92.8,-35.6,0.]
    v.loc[len(v)]=['weekB',93.04,-34.56,0.]
    xy=cart(v.x.to_numpy(),v.y.to_numpy())
    labels={}
    for s,q in m.lines():
        if not s.startswith('Ocean'):continue
        b=sh.Polygon(cart(q[:,0],q[:,1]))
        key='caption18' if '2018' in s else 'proposal'
        labels[key]=labels[key].union(b) if key in labels else b
    obj=m.json.loads((HERE.parent/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    labels['traced18']=sh.union_all([sh.make_valid(p.base.geo(f)) for f in obj['features'] if f['properties']['kind']=='covered'])
    pts=sh.points(xy)
    for k,b in labels.items():v[k+'_km']=sh.distance(pts,b.boundary)*np.where(sh.contains(b,pts),-1,1)
    return v,xy
def points():
    v,xy=compare_pts()
    t=[]
    j,i=np.mgrid[-3:3.01:.15,-3:3.01:.15]
    radii=np.hypot(i,j).ravel()
    d=xy[:,None,:]+np.c_[i.ravel(),j.ravel()][None,:,:]
    for n in (10,11,18):
        z,clip=ground(n)
        uv=p.to_pixels(d,n);u=p.to_pixels(xy,n)
        valid=(u[:,0]>=MARGIN)&(u[:,1]>=MARGIN)&(u[:,0]<clip.shape[1]-MARGIN)&(u[:,1]<clip.shape[0]-MARGIN)
        for color,closing,b in p.mass(n):
            q=v.copy()
            q['n']=n;q['color']=int(color);q['closing']=closing
            q['on_map']=valid;q['u']=u[:,0];q['v']=u[:,1]
            w=map_coordinates(b.astype(float),uv[...,::-1].reshape(-1,2).T,order=0,cval=np.nan).reshape(d.shape[:2])
            q['graph_km']=np.where(valid,cKDTree(z[b&clip]).query(xy)[0]-cKDTree(z[~b&clip]).query(xy)[0],np.nan)
            q['center']=np.where(valid,w[:,np.argmin(radii)],np.nan)
            for r in (1,3):q['green'+str(r)]=np.where(valid,w[:,radii<=r].mean(axis=1),np.nan)
            t.append(q)
    a=pd.concat(t,ignore_index=True)
    a.to_csv(HERE/'panel.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.8f')
    v=a.query('n==18 and color==60 and closing==1').copy().set_index('id')
    f=a[a.n==18].groupby('id')
    for key in ('graph_km','green3'):
        v[key+'_min']=f[key].min();v[key+'_max']=f[key].max()
    # Negative = within, and >3 km = outside by more than margin. Within a pixel of an edge use caution.
    v.to_csv(HERE/'centers.csv',float_format='%.7f')
    print(v.loc[['B0001','B0006','B0025','U2_1','U2_2','P12','chart','2110_chart','Pinho_C','weekB'],
                  ['caption18_km','traced18_km','graph_km','graph_km_min','graph_km_max','green3']].round(2).to_string())
    w=v[(v.km2>0)&v.on_map]
    print('in frame',len(w),'caption',(w.caption18_km<0).sum(),'traced',(w.traced18_km<0).sum(),'center',w.center.sum())
    print(pd.crosstab([w.caption18_km<0,w.traced18_km<0],np.where(w.graph_km_min>3,'outside',np.where(w.graph_km_max< -3,'inside','edge'))))
@lru_cache()
def coords(n):
    # The common grid is truncated at 32S, retain that same domain throughout.
    keep=(m.X>=90.)&(m.Y>=-37.)
    uv=p.to_pixels(cart(m.X[keep],m.Y[keep]),n)
    margin=ground(n)[1]
    in_sample=np.zeros_like(m.X,bool)
    in_sample[keep]=map_coordinates(margin,uv[:,::-1].T,order=0,cval=0)
    return keep,uv,in_sample
def cover(n=18):
    keep,uv,ins=coords(n)
    for c,b,h in p.mass(n):
        fill=np.zeros_like(m.X,bool)
        fill[keep]=map_coordinates(h,uv[:,::-1].T,order=0,cval=0)
        yield int(c),b,fill,ins
@lru_cache()
def principal():
    return next((f,ins) for c,b,f,ins in cover(18) if c==60 and b==1)
def test(mask,fill,roi):
    seen=m.sumkm(mask&roi);pos=m.sumkm(fill&roi);both=m.sumkm(mask&fill&roi)
    return dict(labelled=seen,reference=pos,both=both,extra=seen-both,missing=pos-both,
                precision=both/seen if seen else np.nan,recall=both/pos if pos else np.nan,IoU=both/(seen+pos-both))
def interior(fill,ins,width=3.):
    # Approximate signed margin measured inward from nearest opposite-colour cell centre.
    def d(b):return distance_transform_edt(b,sampling=(1.11,.92))
    return ins&(np.maximum(d(fill&ins),d(~fill&ins))>width)
def area():
    d=common()
    rows=[]
    for n in (10,11,18):
        for c,b,f,ins in cover(n):
            context=interior(f,ins)
            for region,base in [('full',ins),('south33',ins&(m.Y< -33)),('safe33',context&(m.Y< -33)),
                                ('old_empty',context&(m.Y< -33)&(d['frac']<.01))]:
                for source in ['traced','caption']:
                    q=test(d[source],f,base)
                    rows.append(dict(n=n,color=c,closing=b,region=region,source=source,area=m.sumkm(base),**q,
                        extra_over_old=m.sumkm(base*d[source]*(~f)*d['frac'])))
    a=pd.DataFrame(rows)
    a.to_csv(HERE/'maps.csv',index=False,float_format='%.8f')
    print(a.query('n==18 and color==60 and closing==1')[['region','source','labelled','reference','extra','missing','IoU','extra_over_old']].round(3).to_string(index=False))
if __name__=='__main__':points();area()
