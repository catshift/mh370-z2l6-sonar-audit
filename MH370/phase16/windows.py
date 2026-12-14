"""What could the intermittent stations have recorded? A timing window test only."""
from inventory import *
from pyproj import Geod
from functools import lru_cache
import netCDF4 as nc
from scipy.ndimage import map_coordinates
G=Geod(ellps='WGS84')
T0=1169.416;T2=1177.443
MID=1493.
def paths():
    p=pd.read_csv(ROOT.parent/'phase8'/'continuations.csv.gz')
    assert len(p)==16200
    p=p[['site','case','source_s','source_x','lon','south','seconds2']].copy()
    p['emit']=T2+p.seconds2
    return p
def line():
    sys.path.insert(0,str(ROOT.parent/'phase14'))
    import arrival
    s,x=arrival.nodes(20000)
    a=np.arange(440,821)*.05
    return pd.DataFrame(dict(site='arc',case=np.arange(len(a)),lon=np.interp(a,s,x),south=a,emit=T2))
def index(x,y):
    out={}
    for sn,r in sites().iterrows():
        out[sn]=G.inv(x,y,np.full(len(x),r.lon),np.full(len(x),r.lat))[2]
    return out
@lru_cache(None)
def bounds(sn):
    d=records().query('sn==@sn and start < 8500 and stop > 900')
    return d.start.to_numpy(),d.stop.to_numpy()
def gap(sn,t):
    # Positive within a window, negative outside.
    low,high=bounds(sn)
    return np.maximum.reduce([np.minimum(t-i,j-t) for i,j in zip(low,high)])
def margins(sn,a,b):
    x,y=bounds(sn)
    return np.maximum.reduce([np.minimum(b-i,j-a) for i,j in zip(x,y)]),np.maximum.reduce([np.minimum(a-i,j-b) for i,j in zip(x,y)])
def runframe(p):
    dist=index(p.lon.to_numpy(),-p.south.to_numpy())
    emit=p.emit.to_numpy()
    ans={};counts=[]
    for name,lo,hi in [('point',MID,MID),('near',1486.,1500.),('broad',1430.,1570.)]:
        c={}
        for sn,d in dist.items():
            a=emit+d/hi;b=emit+d/lo
            if name=='point':
                ans[f'arr{sn}']=a;ans[f'dist{sn}']=d
            any1,all1=margins(sn,a,b)
            if name=='point':
                assert np.allclose(gap(sn,a),all1)
                ans[f'hold{sn}']=all1
            if name=='near':
                ans[f'any{sn}']=any1;ans[f'all{sn}']=all1
            # A conservative interior. Uncertainty allowances are illustrative.
            pad=25 if sn in (3274,3275) else 5
            c[sn]={'any':any1>=0,'full':all1>=0,'inner':all1>=pad}
        for k in ['any','full','inner']:
            v={s:cc[k] for s,cc in c.items()}
            v['Perth']=v[3315]|v[3376];v['Scott']=v[3250];v['Portland']=v[3274]|v[3275]
            n=v['Perth'].astype(int)+v['Scott']+v['Portland']
            v.update(two=n>=2,three=n==3,PS=v['Perth']&v['Scott'],PP=v['Perth']&v['Portland'],SP=v['Scott']&v['Portland'],none=n==0)
            for site,sub in p.groupby('site'):
                ix=sub.index.values
                counts.append(dict(site=site,speed=name,mode=k,n=len(ix),**{str(h):int(w[ix].sum()) for h,w in v.items()}))
    return pd.concat([p,pd.DataFrame(ans)],axis=1),pd.DataFrame(counts)
TERRAIN={'floor1.nc':('https://upwell.pfeg.noaa.gov/erddap/griddap/etopo180.nc?altitude[(-45):1:(-12)][(75):1:(144)]','altitude'),
    'floor22.nc':('https://oceanwatch.pifsc.noaa.gov/erddap/griddap/ETOPO_2022_v1_60s.nc?z[(-45):1:(-12)][(75):1:(144)]','z')}
@lru_cache(None)
def topo(f):
    url,z=TERRAIN[f]
    p=CACHE/f
    if not p.exists():
        r=requests.get(url,timeout=180);r.raise_for_status();p.write_bytes(r.content)
    with nc.Dataset(p) as g:
        y,x,a=[np.array(g[k][:],dtype='<f8') for k in ('latitude','longitude',z)]
    sig=hashlib.sha256(y.tobytes()+x.tobytes()+a.tobytes()).hexdigest()
    assert sig=={'floor1.nc':'72556e79acd722ed544330d826b8f051c5056cfd878a230783bc240b950388be',
                 'floor22.nc':'83fff22186f54422f2bc51cddbc54044b524ccf0b355e1f31b910be6be8e14ca'}[f]
    assert a.shape==(1981,4141) and np.all(np.isfinite(a)) and abs(a).max()<12000.
    print(f,sig,flush=True)
    return x,y,a
def inspect(x,y,sn,s,interval=1200.):
    az,_,length=G.inv(x,y,s.lon,s.lat)
    n=int(np.ceil(length/interval))
    q=G.fwd_intermediate(x,y,az,n-1,length/n,return_back_azimuth=False)
    xx,yy=np.asarray(q.lons),np.asarray(q.lats)
    t=np.arange(1,n)*length/n/1000
    far=(t>100.)&(length/1000-t>100.)
    out=dict(sn=sn,length=length/1000)
    for k,f in [('old','floor1.nc'),('new','floor22.nc')]:
        u,v,z=topo(f)
        i=(yy-v[0])*60.;j=(xx-u[0])*60.
        assert min(i)>=0. and max(i)<len(v)-1 and min(j)>=0. and max(j)<len(u)-1
        h=-map_coordinates(z,[i,j],order=1)
        at=np.where(far,h,np.inf).argmin()
        out.update({k+'_min':h.min(),k+'_far':h[at],k+'_far_lon':xx[at],k+'_far_lat':yy[at],
            k+'_land':sum(h<0)*length/n/1000,k+'_shelf':sum((h<200)&far)*length/n/1000,k+'_shallow':sum((h<1000)&far)*length/n/1000})
    return out
def terrain(a,p):
    out=[]
    subset=p.drop_duplicates('site')[['site','source_s','source_x']].rename(columns={'source_s':'south','source_x':'lon'})
    subset=pd.concat([subset,pd.DataFrame([dict(site='Bmid',south=34.56,lon=93.04)])],ignore_index=True)
    for sn,s in sites().iterrows():
        for row in pd.concat([a,subset],ignore_index=True).itertuples():
            out.append(dict(site=row.site,south=row.south,lon=row.lon,**inspect(row.lon,-row.south,sn,s)))
    return pd.DataFrame(out)
def run():
    p=paths()
    a=line()
    x,y=runframe(p);b,c=runframe(a);k=terrain(a,p)
    d=pd.concat([y,c],ignore_index=True)
    for name,z in [('windows',x),('arc',b),('terrain',k)]:
        z.to_csv(ROOT/(name+'.csv.gz'),index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    d.to_csv(ROOT/'availability.csv',index=False,lineterminator='\n')
    print(d[d.speed.eq('near')][['site','mode','n','Perth','Scott','Portland','two','three','PS','none']].to_string(index=False))
    print(k[k.site.ne('arc')][['site','sn','length','new_min','new_far','new_shallow','old_far','old_shallow']].round(1).to_string(index=False))
if __name__=='__main__':run()
