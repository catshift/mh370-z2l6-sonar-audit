"""Independent readings of the Site 2 outlines on U11 and U18. No georeferencing from a traced search polygon."""
from pathlib import Path
import sys
P=Path(__file__).resolve().parent;ROOT=P.parent
sys.path[:0]=[str(ROOT/p) for p in ['phase106','phase15']]
from locations106 import coords,toSD,grid,targets,old
import archive_reports as ar
from pyproj import Transformer
import numpy as np,pandas as pd,shapely as sh
from scipy.ndimage import map_coordinates
from functools import lru_cache
# Boundary and graticule picks at original pixel centres, from the printed axes.
GRAT={
11:[[32,133],[160,129],[288,126],[416,124],[37,276],[164,272],[291,269],[418,266],[42,419],None,None,[421,409]],
18:[[40,110],[189,108],[338,105],[486,103],[46,233],[194,229],[342,226],[491,224],[51,355],None,None,[493,345]]}
BOX={11:np.array([[34,310],[265,40],[485,221],[255,490.]]),
    18:np.array([[43,261],[312,32],[568,187],[300,415.]])}
@lru_cache()
def photo(n):
    a=pd.read_csv(ROOT/'phase15'/'panels.csv')
    q=a[(a.n==n)&(a.xref=={11:32,18:31}[n])].iloc[0]
    record=next(z for z in ar.sources() if z['n']==n)
    ar.get(record)
    with ar.pymupdf.open(ar.CACHE/f'u{n}.pdf') as f:
        b=f.extract_image(int(q.xref))['image']
    assert ar.hashlib.sha256(b).hexdigest()==q.sha
    return np.asarray(ar.Image.open(ar.io.BytesIO(b))).astype(float).mean(2)
def refine(n):
    p=photo(n)
    corners=BOX[n]
    lines=[];support=[]
    for v,(a,b) in enumerate(zip(corners,np.roll(corners,-1,axis=0))):
        d=(b-a)/np.linalg.norm(b-a)
        normal=d[::-1]*[1,-1]
        middle=a+np.linspace(.03,.97,250)[:,None]*(b-a)
        offset=np.arange(-5,5.01,.1)
        uv=middle[:,None,:]+offset[None,:,None]*normal
        c=map_coordinates(p,uv.transpose(2,0,1)[::-1],order=1,mode='nearest')
        w=np.maximum(0,120-c)
        x=(w@offset)/np.maximum(w.sum(axis=1),1)
        use=w.sum(axis=1)>200
        B=np.column_stack([middle@d,np.ones(len(x))])
        for _ in range(4):
            m,inter=np.linalg.lstsq(B[use],x[use],rcond=None)[0]
            r=x-B@[m,inter]
            use=(w.sum(axis=1)>200)&(abs(r)<.75)
        assert use.sum()>125
        lines.append(np.r_[normal-m*d,-(normal@a+inter)])
        support.append(dict(week=n,edge=v,n=use.sum(),rms=np.sqrt(np.mean(r[use]**2)),intercept=inter,slope=m))
    corners2=[]
    for a,b in zip(np.roll(lines,1,axis=0),lines):
        z=np.cross(a,b);corners2.append(z[:2]/z[2])
    return np.array(corners2),support
def controls(n):
    p=photo(n)
    rec=[]
    for k,t in enumerate(GRAT[n]):
        if t is None:continue
        i,j=t
        a=p[j-4:j+5,i-4:i+5]
        y,x=np.indices(a.shape)
        u=np.column_stack([np.ones(a.size),x.ravel(),y.ravel()])
        m=np.linalg.lstsq(u,a.ravel(),rcond=None)[0]
        b=(u@m).reshape(a.shape)-a
        w=np.maximum(0,b-2.)**1.5
        xi=i-4+np.sum(w*x)/w.sum();yi=j-4+np.sum(w*y)/w.sum()
        rec.append(dict(week=n,point=k,x=95.5+.5*(k%4),y=-31.5-.5*(k//4),
                  u=i,v=j,xc=xi,yc=yi,contrast=b.max()))
    return pd.DataFrame(rec)
def projection(name):
    return Transformer.from_crs('EPSG:4326',{'aeqd':'+proj=aeqd +lon_0=96.25 +lat_0=-32 +ellps=WGS84','utm':'EPSG:32747',
          'tmerc':'+proj=tmerc +lon_0=93 +lat_0=-32 +ellps=WGS84'}[name],always_xy=True)
T=projection('aeqd')
def xy(x,y):return np.column_stack(T.transform(x,y))*.001
def ll(z):return T.transform(z[:,0]*1000,z[:,1]*1000,direction='INVERSE')
def fit(n,c,proj='aeqd',read='auto'):
    a=projection(proj)
    p=np.column_stack(a.transform(c.x.values,c.y.values))*.001
    u=c[['xc','yc'] if read=='auto' else ['u','v']].to_numpy()
    def solve(q):
        M=np.column_stack([u,np.ones(len(u))])
        return np.linalg.lstsq(M[q],p[q],rcond=None)[0]
    def predict(v,m):return np.column_stack([v,np.ones(len(v))])@m
    simple=solve(np.ones(len(c),bool))
    err=np.linalg.norm(p-predict(u,simple),axis=1)
    alt=[solve(np.arange(len(c))!=j) for j in range(len(c))]
    held=np.array([np.linalg.norm(p[j]-predict(u[j:j+1],m)[0]) for j,m in enumerate(alt)])
    def ground(v,m):
        z=predict(v,m)*1000.
        return xy(*a.transform(*z.T,direction='INVERSE'))
    return ground,[simple]+alt,c.assign(fit=err,held=held,proj=proj,read=read)
def boxes():
    out={};stats=[];co=[];e=[]
    for n in (11,18):
        v,rows=refine(n);e+=rows
        c=controls(n)
        print(n,'refined corners',v.round(3))
        for proj in ('aeqd','utm','tmerc'):
            for read in ('auto','hand'):
                ground,solutions,info=fit(n,c,proj,read)
                co.append(info)
                for j,m in enumerate(solutions):
                    for tag,x in [('hand',BOX[n]),('edge',v)]:
                        key=(n,proj,read,j-1,tag)
                        z=ground(x,m)
                        a=sh.Polygon(z)
                        assert a.is_valid
                        out[key]=a
                        lon,lat=ll(z)
                        for i in range(4):
                            stats.append(dict(week=n,proj=proj,read=read,omit=j-1,method=tag,vertex=i,lon=lon[i],lat=lat[i],area=a.area))
    pd.DataFrame(e).to_csv(P/'lines.csv',index=False,float_format='%.11g')
    pd.DataFrame(stats).to_csv(P/'corners.csv',index=False,float_format='%.11g')
    c=pd.concat(co,ignore_index=True);c.to_csv(P/'ticks.csv',index=False,float_format='%.10g')
    print(c.groupby(['week','proj','read']).agg(fit=('fit','mean'),loo=('held','mean'),high=('held','max')).round(3))
    return out
def trace():
    a=ar.json.loads((ROOT/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    v=next(q for q in a['features'] if q['properties']['site']=='site-2')
    return sh.transform(sh.make_valid(sh.geometry.shape(v['geometry'])),lambda p:xy(*p.T))
if __name__=='__main__':boxes()
