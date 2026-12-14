"""Independent aggregate of the finest four-mosaic mask, the peer test and two 2018 drawings."""
from caption import *
import numpy as np,pandas as pd
import shapely as sh
from shapely.geometry import shape
from PIL import Image
from pyproj import Transformer,Geod
from scipy.spatial import cKDTree
from rasterio.features import rasterize
from rasterio.transform import from_origin
from functools import lru_cache
D=.01
x=85.5+(np.arange(1200)+.5)*D
y=-32-(np.arange(700)+.5)*D
X,Y=np.meshgrid(x,y)
WGS=Geod(ellps='WGS84')
crs='+proj=aeqd +lat_0=-35.5 +lon_0=92.5 +datum=WGS84 +units=m +no_defs'
metre=Transformer.from_crs(4326,crs,always_xy=True).transform
degree=Transformer.from_crs(crs,4326,always_xy=True).transform
cell=np.array([abs(WGS.polygon_area_perimeter([0,D,D,0], [v-D/2,v-D/2,v+D/2,v+D/2])[0])*1e-6 for v in y])[:,None]
A=np.broadcast_to(cell,X.shape)
def native(phase=0):
    """Aggregate nonblank runs, row-by-row exact counts, surface element approximation at 5m."""
    z=np.load(HERE.parent/'phase6'/'.cache'/f'runs_{phase}.npz')
    hist=z['hist']
    r,l,h=z['runs'].T
    assert l[0]==0 and h[-1]==227999
    # Each valid interval lies in between adjacent blank intervals of the same row.
    k=np.flatnonzero(r[1:]==r[:-1])
    j=r[k];l0=h[k]+1;r0=l[k+1]
    assert np.array_equal(np.bincount(j,r0-l0,minlength=len(hist)),hist[:,1:].sum(axis=1))
    # Sampling positions move in the sensitivity runs. Integrate the same 5 m cells.
    lat=-32.6-(np.arange(152000)+.5)*.00005
    s=1-WGS.es*np.sin(np.deg2rad(lat))**2
    dA=(WGS.a*1e-3*np.deg2rad(.00005))**2*(1-WGS.es)*np.cos(np.deg2rad(lat))/s**2
    # Prefix difference method on 0.01 degree columns. Add two fractional endpoints.
    w=dA[j];nc=1141
    off=(j//200)*nc
    def accumulate(end):
        io=off+end//200
        return (np.bincount(io,weights=w*200,minlength=760*nc).reshape(760,nc),
                np.bincount(io,weights=w*(end%200),minlength=760*nc).reshape(760,nc))
    a,b=accumulate(l0)
    c,d=accumulate(r0)
    full=(np.cumsum(a-c,axis=1)+d-b)[:,:-1]
    assert abs(full.sum()-dA@hist[:,1:].sum(axis=1))<1e-5
    assert abs(full.sum()-120536.73)<.1
    grid=np.zeros_like(X)
    grid[60:,:1090]=full[:640,50:]
    ratio=grid/A
    assert ratio.min()>-1e-7 and ratio.max()<1+1e-7
    return np.where(ratio<1e-7,0.,np.where(ratio>1.-1e-7,1.,ratio))
def xy9(lon,lat):
    return (np.floor((lon+180)*131072/360).astype(int),
        np.floor((1-np.arcsinh(np.tan(np.deg2rad(lat)))/np.pi)*65536).astype(int))
@lru_cache()
def atlas():
    tt=pd.read_csv(HERE/'tiles.csv')
    assert len(tt)==192 and tt.match.all()
    t=[]
    for row in tt.itertuples():
        j,i=map(int,re.findall(r'\d+',row.name)[-2:])
        f=CACHE/row.name
        assert hashlib.sha256(f.read_bytes()).hexdigest()==row.sha256
        u=np.array(Image.open(f).convert('RGBA'))[:,:,3]
        if f.stat().st_size<250:assert not u.any()
        t.append((i,j,u))
    mi=min(i for i,j,_ in t);mj=min(j for i,j,_ in t)
    ni=1+max(i for i,j,_ in t)-mi;nj=1+max(j for i,j,_ in t)-mj
    assert ni*nj==len(t)
    panel=np.zeros((nj,256,ni,256),'u1')
    for i,j,u in t:panel[j-mj,:,i-mi,:]=u
    return panel.reshape(nj*256,ni*256),mi*256,mj*256
def alpha(x,y):
    a,i0,j0=atlas();i,j=xy9(x,y)
    i=i-i0;j=j-j0
    inside=(i>=0)&(i<a.shape[1])&(j>=0)&(j<a.shape[0])
    return np.where(inside,a[j.clip(0,a.shape[0]-1),i.clip(0,a.shape[1]-1)],0)
def nine():
    # 3 x 3 sublocations, 0.0033 degrees apart, collapse with a 3-of-9 rule.
    p=X*0
    for delta in (-.0033,0,.0033):
        for gamma in (-.0033,0,.0033):p+=alpha(X+delta,Y+gamma)>0
    return p.astype('u1')
def lines():
    for p in load(18).iter('Placemark'):
        label=p.findtext('name') or ''
        if not label.startswith(('Ocean','Australia/','Arc 7')):continue
        for c in p.iter('coordinates'):
            a=np.array([list(map(float,v.split(',')[:2])) for v in c.text.split()])
            yield label,a
def burn(poly):
    return rasterize([(poly,1)],out_shape=X.shape,transform=from_origin(85.5,-32,D,D),dtype=np.uint8).astype(bool)
@lru_cache()
def domains():
    poly={}
    for label,a in lines():
        if label.startswith('Arc'):
            s=a[(a[:,1]>=-43)&(a[:,1]<=-27)]
            line=sh.LineString(np.stack(metre(*s[np.argsort(s[:,1])].T),axis=1))
            continue
        k='plan' if '2024' in label else ('caption' if '2018' in label else 'outline')
        b=sh.Polygon(a)
        if not b.is_valid:b=b.buffer(0)
        poly[k]=poly[k].union(b) if k in poly else b
    n=max(int(line.length/500),500)
    samples=sh.get_coordinates(sh.line_interpolate_point(line,np.linspace(0,line.length,n)))
    gx,gy=metre(X,Y)
    dist,ix=cKDTree(samples).query(np.column_stack((gx.ravel(),gy.ravel())),workers=4)
    tangent=np.gradient(samples,axis=0)
    dx,dy=(np.column_stack((gx.ravel(),gy.ravel()))-samples[ix]).T
    side=np.sign(dx*tangent[ix,1]-dy*tangent[ix,0])
    arc=(side*dist).reshape(X.shape)/1000.
    along=np.asarray(degree(*samples.T)[1])[ix].reshape(X.shape)
    u=json.loads((HERE.parent/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    poly['traced']=sh.union_all([sh.make_valid(shape(f['geometry'])) for f in u['features'] if f['properties']['kind']=='covered'])
    return dict(arc=arc,along=along,**{k:burn(g) for k,g in poly.items()})
def masks():
    for name,region in [('all',np.ones_like(X,bool)),('25nm',abs(domains()['arc'])<=25*1.852),('40nm',abs(domains()['arc'])<=40*1.852),
                        ('proposal',domains()['plan']),('outline',domains()['outline'])]:yield name,region
def at(x,y):return np.floor((-32-y)/D).astype(int),np.floor((x-85.5)/D).astype(int)
def sumkm(z):return float((A*z).sum())
def run():
    n=nine();m=n>=3;f=native()
    print('total',sumkm(f),sumkm(m),flush=True)
    u=domains()
    cap=u['caption'];tr=u['traced']
    rows=[]
    for name,s in masks():
        def meas(a):return sumkm(s*a)
        rows.append(dict(region=name,area=meas(1),z9=meas(m),native=meas(f),
            z9_excess=meas(m*(1-f)),z9_missed=meas((~m)*f),mean9_area=meas(n/9),alpha_center=meas(alpha(X,Y)>0),
            native_one_third=meas(f>=.33),native99=meas(f>=.99),inside_outline_unseen=meas(u['outline']*(1-f)),
            outline=meas(u['outline']),no_z9_in_outline=meas(u['outline']&~m),oi18=meas(cap),traced=meas(tr),
            caption_only=meas(cap&~tr),trace_only=meas(tr&~cap),combined=meas(cap|m),fine_caption=meas(cap+(~cap)*f),
            fine_trace=meas(tr+(~tr)*f),new_caption_only=meas(cap*(~tr)*(1-f)),new_trace_only=meas(tr*(~cap)*(1-f))))
    a=pd.DataFrame(rows);a.to_csv(HERE/'support.csv',index=False,float_format='%.8f')
    print(a[['region','area','native','z9','z9_excess','z9_missed','oi18','combined','fine_trace','new_caption_only','new_trace_only']].round(2).to_string(index=False))
    ref=json.loads(entries()['results/unblinded_summary.json'])['coverage_accounting']
    for i,z in enumerate([25,40],1):
        d=ref[f'corridor_{z}nm_32S_39S']
        for name,key in [('area','total_area_km2'),('z9','atsb_phase2_exact_km2'),('oi18','oi2018_total_km2'),('combined','pre_2025_cumulative_km2')]:
            assert abs(a[name].iloc[i]-d[key])<.051,(name,key,a[name].iloc[i],d[key])
    v=pd.read_csv(HERE.parent/'phase6'/'void_ranking.csv')
    j,i=at(v.x.to_numpy(),v.y.to_numpy())
    b=v[['id','x','y','km2','native_clear_m']].copy()
    b['site_z9_alpha']=alpha(v.x.to_numpy(),v.y.to_numpy())
    b['tile9_cell_count']=n[j,i]
    b['z9_covered']=m[j,i]
    b['native_fraction']=f[j,i]
    b['caption18']=cap[j,i]
    b['traced18']=tr[j,i]
    b['merged']=b.z9_covered|b.caption18
    b.to_csv(HERE/'controls.csv',index=False,float_format='%.9f')
    print(len(b),(b.site_z9_alpha>0).sum(),b.z9_covered.sum(),b.caption18.sum(),b.traced18.sum(),b.merged.sum())
    print(b[b.id.isin(['B0001','B0006','B0025'])].round(3).to_string(index=False))
    np.savez_compressed(CACHE/'common.npz',frac=f,n=n,**u)
if __name__=='__main__':run()
