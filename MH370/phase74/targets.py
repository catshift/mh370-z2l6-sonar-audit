"""Independent reconstruction of #25167714 from inert data with GA fine coverage and alternative 2018 charts."""
from pathlib import Path
import sys,re,xml.etree.ElementTree as et
P74=Path(__file__).resolve().parent
C74=P74/'.cache';C74.mkdir(exist_ok=True)
sys.path[:0]=[str(P74.parent/p) for p in ('phase73','phase34')]
from mesh import *
from archive72 import entry,members,json
from source72 import grid72
import reports as rep
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from scipy.special import expit
from functools import lru_cache
import shapely as sh
@lru_cache()
def datum(name):return json.loads(entry(9,name+'.json'))
audit=datum('unblinded_top10_targets')
top=pd.DataFrame(audit['top10_targets'])
R=6371.0088;K=np.deg2rad(1.)*R
def xyz(x,y):
    p,d=np.deg2rad(np.asarray(y)),np.deg2rad(np.asarray(x))
    return R*np.stack([np.cos(d)*np.cos(p),np.sin(d)*np.cos(p),np.sin(p)],axis=-1)
def sep(chord):return 2*R*np.arcsin(chord/(2*R))
def dist(x,y,X,Y):return sep(np.linalg.norm(xyz(x,y)-xyz(X,Y),axis=-1))
def marks(b):
    assert b'<!ENTITY' not in b.upper() and b'<!DOCTYPE' not in b.upper()
    xml=et.fromstring(b)
    for obj in xml.iter():obj.tag=obj.tag.split('}')[-1]
    for m in xml.iter('Placemark'):
        yield m.findtext('name',''),m
@lru_cache()
def setup():
    fixes=[];counts=[]
    for file,b in members(9):
        if not ((' - Phase ' in file or '/tracking_' in file) and file.endswith('.kml')):continue
        n=0
        for label,m in marks(b):
            sp=re.search(r'(\d+(?:\.\d+)?)\s*kts',label,re.I)
            t=m.findtext('.//Point/coordinates','')
            if not t or not sp or float(sp[1])>=5:continue
            x,y=map(float,t.split()[0].split(',')[:2])
            if 82<=x<=104 and -41<=y<=-25:fixes.append((x,y));n+=1
        counts.append(n)
    assert sorted(counts)==sorted(audit['armada_on_station_fixes'].values())
    ref=dict(rep.m.lines())
    for s,m in marks(entry(9,'doc.kml')):
        if s not in ['Arc 7 at 20000ft','Ocean Infinity 2018 search']:continue
        v=np.array([list(map(float,a.split(',')[:2])) for a in m.findtext('.//LineString/coordinates').split()])
        assert np.array_equal(v,ref[s])
        if s.startswith('Arc'):
            q=v[(v[:,0]>70)&(v[:,1]>=-43)&(v[:,1]<=-15)]
            a,b=q[np.argsort(q[:,1])].T
            y=np.linspace(b[0],b[-1],10000)
            arc=xyz(np.interp(y,b,a),y)
        else:
            assert abs(float(rep.m.WGS.inv(*v[0],*v[-1])[2])/1.e3-190.90)<.01
            closed=sh.Polygon(v)
    f=np.array(fixes)
    return cKDTree(xyz(*f.T)),cKDTree(arc),closed
def cross(x,y):
    tree=setup()[1]
    u=xyz(np.asarray(x,dtype=float),np.asarray(y,dtype=float))
    l,i=tree.query(u,workers=4)
    # Unit-vector dot product gives the sign of angular range difference.
    sign=np.where(((u-tree.data[i])@xyz(64.467,1.648))<=0,1,-1)
    return (sign*sep(l)/1.852).astype('f')
@lru_cache()
def tracemap():
    obj=json.loads((P74.parent/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    region=sh.union_all([sh.make_valid(sh.geometry.shape(f['geometry'])) for f in obj['features'] if f['properties']['kind']=='covered'])
    sh.prepare(region)
    return region
@lru_cache()
def chartmaps():
    return {(int(c),r):z for c,r,z in rep.p.mass(18)}
def chart(x,y):
    v=rep.p.to_pixels(rep.cart(x,y),18)
    def sample(z):return map_coordinates(z,v[:,::-1].T,order=0,cval=0)
    ins=sample(rep.ground(18)[1])&(y< -33.)
    return ins,sample(chartmaps()[60,1])
def make(n,extended=None,folder=C74):
    ix=NAMES.index(n)
    if extended is None:
        a=np.load(C72/(n+'_check.npz'))
        x,y,h=grid72(n)
        fine=np.load(C73/(n+'.npz'))
    else:
        x,y,h,a,fine=extended
    dx=x[1]-x[0];dy=y[0]-y[1]
    x=x.astype('f');y=y.astype('f')
    W=(K*dx*np.cos(np.deg2rad(y))).astype('f')
    gy,gx=np.gradient(h.astype('f'))
    # slope in metres / metre
    s=np.degrees(np.arctan(np.hypot(gx/((K*dx*1000*np.cos(np.deg2rad(y))).astype('f')[:,None]),gy/np.float32(K*dy*1000.))))
    assert s.dtype==np.float32
    X,Y=np.meshgrid(x,y)
    D=cross(X,Y)
    s[~np.isfinite(s)]=0
    keep=(Y>=-33-ix)&((Y<=-32) if ix==0 else (Y< -32-ix))&(abs(D)<=40)&np.isfinite(h)
    j,i=np.where(keep)
    px=X[j,i];py=Y[j,i]
    area=((dy*K)*W[j]).astype('f')
    ship,arc,closed=setup()
    shipkm=sep(ship.query(xyz(px,py),distance_upper_bound=17,workers=4)[0].clip(max=17))
    caption=sh.contains_xy(closed,px,py)
    inside,green=chart(px,py)
    traced=sh.contains_xy(tracemap(),px,py)
    total=fine['n'][j,i]
    frac=(total-fine['internal'][j,i]-fine['ocean'][j,i])/np.maximum(1,total)
    inner=fine['internal'][j,i]/np.maximum(1,total)
    data=dict(j=j,i=i,lon=px,lat=py,d=D[j,i],z=h[j,i],s=s[j,i],area=area,key=key(px,py),coarse=a['cov'][j,i],
          alpha=a['alt'][j,i],cap=caption,ship=shipkm,green=green,inside=inside,traced=traced,fine=frac,internal=inner)
    np.savez_compressed(folder/(n+'.npz'),**data)
    return data
def key(x,y):return np.floor((y+39)/.045).astype('i4')*10000+np.floor((x-85)/.055).astype('i4')
def data(n):
    with np.load(C74/(n+'.npz')) as f:return dict(f)
def residual(s,cov,oi,boat,case='default'):
    # The assumed logistic response curves are not field measurements.
    if case=='flat':s=np.full_like(s,-300.)
    old=.90*expit((15.-s)/3.5)
    new=expit((18.-s)/4.)
    a=old*cov;b=.85*new*oi;c=.90*new*boat
    if case=='dependent':return 1.-np.maximum(np.maximum(a,b),c)
    return (1.-a)*(1.-b)*(1.-c)
def summarise(n,t,extra=None):
    a=t['area'];q=t['s']
    code,idx=np.unique(t['key'],return_inverse=True)
    total=np.bincount(idx,a)
    def mean(u):return np.bincount(idx,u*a)/total
    def pct(u):return 100*mean(u.astype(float))
    def high(u):
        v=np.zeros(len(code));np.maximum.at(v,idx,u);return v
    model={'caption':t['cap'],'chart':np.where(t['inside'],t['green'],t['cap']),'trace':t['traced']}
    base=t['coarse'];boat=t['ship']<=5.5
    result=dict(band=n,key=code,n=np.bincount(idx),area=total,lon=mean(t['lon']),lat=mean(t['lat']),d=mean(t['d']),
             z=mean(t['z']),slope=mean(q),maxs=high(q),steep=pct(q>=15),mosaic=pct(base),alpha=pct(t['alpha']),
             fine=pct(t['fine']),inner=pct(t['internal']),ins=pct(t['inside']),boat=pct(boat))
    for name,mask in model.items():
        result[name]=pct(mask)
        for prod in ['coarse','fine']:
            u=t[prod]
            result[name+'_'+prod]=mean(residual(q,u,mask,boat))
    result['caption_flat']=mean(residual(q,base,t['cap'],boat,'flat'))
    result['caption_dep']=mean(residual(q,base,t['cap'],boat,'dependent'))
    for r in [0,3,5.5,8]:
        result['fine_ship'+str(r)]=mean(residual(q,t['fine'],model['chart'],t['ship']<=r))
    # mixture over fine-covered and fine-blank strata, allowing for dependence
    photo=model['chart']
    result['fine_dep']=mean(t['fine']*residual(q,1,photo,boat,'dependent')+(1.-t['fine'])*residual(q,0,photo,boat,'dependent'))
    result['fine_flat']=mean(residual(q,t['fine'],photo,boat,'flat'))
    result['chart_alpha']=mean(residual(q,t['alpha'],photo,boat))
    if extra is not None:
        for name,arr in extra.items():result[name]=mean(arr)
    v=pd.DataFrame(result)
    S=a.sum()
    counts={'corridor_area_km2':S,'mosaic_imaged_km2':a[base].sum(),'mosaic_unimaged_km2':a[~base].sum(),
            'oi2018_km2':a[t['cap']].sum(),'oi2526_km2':a[boat].sum(),'steep_ge15_km2':a[q>=15].sum(),
            'mean_survival_ind':np.average(residual(q,base,t['cap'],boat),weights=a)}
    checks=[]
    for k,b in counts.items():
        target=audit['band_coverage_stats'][n][k]
        checks.append(dict(band=n,key=k,calc=b,reported=target,delta=float(b)-target))
    print(n,len(v),sum(total>=6),float(S),np.round([r['delta'] for r in checks],5),flush=True)
    return v[total>=6],checks
def run(rebuild):
    out=[];val=[]
    for n in NAMES:
        t=make(n) if rebuild or not (C74/(n+'.npz')).is_file() else data(n)
        g,s=summarise(n,t)
        val.extend(s);out.append(g)
    v=pd.concat(out,ignore_index=True)
    print(len(v),v.area.sum(),flush=True)
    v.to_csv(P74/'cells.csv.gz',index=False,float_format='%.11f',compression={'method':'gzip','mtime':0})
    pd.DataFrame(val).to_csv(P74/'bands.csv',index=False,float_format='%.9f')
    q=top[['band','lon','lat']].copy();q['key']=key(q.lon,q.lat)
    print(q.merge(v,on=['band','key'])[['lon_y','lat_y','d','slope','maxs','mosaic','fine','caption','chart','trace','caption_coarse','chart_fine']].round(4).to_string(index=False))
    assert len(v)==audit['corridor_cells'] and abs(v.area.sum()-audit['corridor_total_area_km2'])<.05
if __name__=='__main__':run('rebuild' in sys.argv)
