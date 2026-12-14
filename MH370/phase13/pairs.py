"""Repeated gap geometry on the 2014–17 public display products, not event identification."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase10'))
from regions import *
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
import geodata as gd
from study import readij,scales,opens,usable
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt
from contextlib import ExitStack
from functools import lru_cache
SENSORS=('AUV','Tow','Go','DHJ')
def diff(x,y=0.):
    return (x-y+90.)%180.-90.
def out(phase=0,diag=True):
    groups,km,x,y,n=st.runs_by_id(phase,diag)
    a=st.table(phase,diag)
    a['s'],a['r']=arc.offset(a.cx.values,a.cy.values)
    a['normal']=arc.normal(a.s.values)[1]
    assert len(a)==len(groups)
    return a,groups,x,y
def surface(group,x,y,cx,cy):
    # native 5 m lattice of the chosen connected component. Metric centroid-relative positions
    mx,my=scales(cy)
    j,l,r=group.T;n=r-l+1
    c=np.repeat(j,n);k=np.repeat(l,n)+np.arange(n.sum())-np.repeat(n.cumsum()-n,n)
    dx=(x[k]-cx)*mx
    dy=(y[c]-cy)*my
    assert np.hypot(dx.mean(),dy.mean())<.05
    return np.column_stack([dx,dy])
def azimuth(a):
    return np.degrees(np.arctan2(a[:,0],a[:,1]))%180.
def along_across(pts,normal):
    co=np.cos(np.deg2rad(normal));si=np.sin(np.deg2rad(normal))
    return pts@np.array([[-co,si],[si,co]])
def stats_one(p,r,x,y,files):
    q=surface(r,x,y,p.cx,p.cy)
    v,w=np.linalg.eigh(q.T@q/len(q))
    normal=p.normal
    axis=azimuth(w[:,-1].reshape(1,2))[0]
    orient=along_across(q,normal)
    spans=np.ptp(orient,axis=0)
    row=dict(id=p.id,axis=axis,off=diff(axis,normal-90.),along=spans[0],across=spans[1],
            ratio=np.sqrt(v[-1]/max(v[0],.1)),fill=p.km2*1.e6/(p.short_m+5.)/(p.long_m+5.))
    # Inspect perimeters only, to reduce read volume and avoid including other swaths.
    z,l,t=st.component(r)
    pad=16
    d=distance_transform_edt(np.pad(z,pad)==0)
    yy,xx=np.where((d>=3)&(d<=12))
    yy+=t-pad;xx+=l-pad
    assert np.min(yy)>=0 and np.max(yy)<len(y) and np.min(xx)>=0 and np.max(xx)<len(x)
    assert len(xx)
    for key in SENSORS:
        src=files[key];m=src.transform
        c=np.floor((x[xx]-m.c)/m.a).astype(int)
        j=np.floor((y[yy]-m.f)/m.e).astype(int)
        jj,xi=np.unique(j,return_inverse=True)
        ii,yi=np.unique(c,return_inverse=True)
        z=readij(src,ii,jj)[xi,yi]
        row[key]=usable(z).mean()
    row['dominant']=max(SENSORS,key=lambda k:row[k])
    row['fraction']=row[row['dominant']]
    return row
def estimate_one(i,j,a,groups,x,y):
    p=a.iloc[i];q=a.iloc[j]
    if p.r>q.r:p,q=q,p
    normal=(p.normal+q.normal)/2.
    az,_,dist=GEOD.inv(float(p.cx),float(p.cy),float(q.cx),float(q.cy))
    delta=np.deg2rad(az-normal)
    return dict(lo=p.id,hi=q.id,s=(p.s+q.s)*.5,r=(p.r+q.r)*.5,lo_r=p.r,hi_r=q.r,
        separation=dist,across=dist*np.cos(delta),along=-dist*np.sin(delta),bearing=az,
        normal=normal,diff=diff(az,normal),min_area=min(p.km2,q.km2),min_rad=min(p.rad_m,q.rad_m),
        area_ratio=min(p.km2,q.km2)/max(p.km2,q.km2),pair_source=p.dominant if p.dominant==q.dominant else 'mixed',
        quality=min(p.fraction,q.fraction),max_tilt=max(abs(p.off),abs(q.off)),max_span=max(p.across,q.across))
def dice(p,q,normal,k=5):
    # Shift both centres onto the origin. Count shared area with optional sign inversion.
    def one(a):
        g=along_across(a,normal)
        idx=np.rint(g/k).astype(int)
        return idx
    a,b=one(p),one(q)
    # Symmetric near-overlap within one lattice cell after mirroring.
    X=cKDTree(a)
    def score(sign):
        u=b*sign
        alpha=(X.query(u)[0]<=1.).sum()
        beta=(cKDTree(u).query(a)[0]<=1.).sum()
        return (alpha+beta)/(len(a)+len(b))
    return dict(same=score([1,1]),mirror=score([1,-1]),opposite=score([-1,-1]))
def run():
    a,groups,x,y=out()
    print('checking',len(a),len(groups),flush=True)
    with gd.rio.Env(GDAL_CACHEMAX=550000000),ExitStack() as stack:
        files=opens(stack)
        rows=[]
        for i,p in enumerate(a.itertuples()):
            rows.append(stats_one(p,groups[p.code],x,y,files))
            if i%350==0:print('checked',i,flush=True)
    a=a.merge(pd.DataFrame(rows),on='id',validate='one_to_one')
    a.to_csv(ROOT/'shapes.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    g=cKDTree(points(a.cx.values,a.cy.values)).query_pairs(1.55,output_type='ndarray')
    rows=[estimate_one(i,j,a,groups,x,y) for i,j in g]
    d=pd.DataFrame(rows)
    d=d.query('300<=separation<=1500 and area_ratio>=.5 and abs(along)<=100').sort_values('min_area',ascending=False).reset_index(drop=True)
    m=a.set_index('id')
    @lru_cache(None)
    def at(name):
        p=m.loc[name]
        return surface(groups[p.code],x,y,p.cx,p.cy)
    du=pd.DataFrame([dice(at(u.lo),at(u.hi),u.normal) for u in d.itertuples()])
    d=pd.concat([d,du],axis=1)
    d.to_csv(ROOT/'pairs.csv',index=False,float_format='%.7f')
    print('selected',len(d),len(rows))
    print(d.query('min_rad>=35')[['lo','hi','s','r','separation','along','max_tilt','pair_source','quality','mirror']].head(22).round(3).to_string(index=False))
    outrows=[]
    for ratio in [.25,.5,.75]:
        for limit in [30.,100.,200.]:
            for radius in [0.,25.,50.,75.]:
                b=pd.DataFrame(rows)
                f=b[(b.area_ratio>=ratio)&(b.along.abs()<=limit)&(b.min_rad>=radius)&b.separation.between(300,1500)]
                outrows.append(dict(ratio=ratio,limit=limit,radius=radius,n=len(f),**{k:(f.pair_source==k).sum() for k in [*SENSORS,'mixed']}))
    pd.DataFrame(outrows).to_csv(ROOT/'thresholds.csv',index=False)
if __name__=='__main__':run()
