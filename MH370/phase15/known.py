"""2018 published geological investigation sites, not wreck candidates.
See archive_reports.py for source dates, editions.py for complete copies.
Do not redistribute ship fixes. All times of ship fixes are in UTC.
"""
import sys,rasterio
from archive_reports import *
from pyproj import Transformer,Geod
from netCDF4 import Dataset
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0,str(ROOT.parent/'phase12'))
import overlay as o
from regions import arc,base,cov,points,sh
import terrain
G=Geod(ellps='WGS84')
OITRACK='https://raw.githubusercontent.com/trise5631/trise5631.github.io/b296bbc57e0805ee1c679efa062945dd9c5344af/'
DIGEST=['9f31099ff4aa7a3f24b0f856f0cd7caf12098b15803161db592a8e668625fde4',
        'a292b95a9aa9cb7c6dbb94c4f1987ccc05eba228a9215ebed24de4bbfb15b1c9',
        '9f953f670222b5bca755f5fc2a6c6a9d1d9c5e0c762145d4e9c7b64a93ccec04',
        'e3611f100979cd094095e75c9a519a101abefe61314c8e3221a5608e2eb4e233']
# Report 2 page 2 (numeric reading with first dot removed or second dot removed).
# U11 page 3 POI 12, U12 page 3 POI 13 and 14. Date is the ROV label only.
CASES=[('U2_1',2,503038.27,6082066.66,4251.,46,'',1),
       ('U2_1b',2,503038.27,608.206666,4251.,46,'',1),
       ('U2_2',2,399289.58,6093679.66,4046.28,46,'',1),
       ('P12',11,172844.1,6438229.26,2834.,47,'2018-04-04',3),
       ('P13',12,203064.16,6469209.01,1812.704,47,'2018-04-10',3),
       ('P14',12,256614.98,6457973.7,1217.825,47,'2018-04-10',3)]
@lru_cache(None)
def ships():
    data=[]
    for i,sha in enumerate(DIGEST,1):
        file=CACHE/f'sc{i}.js'
        if not file.exists():
            r=requests.get(OITRACK+file.name,timeout=80);r.raise_for_status()
            file.write_bytes(r.content)
        buf=file.read_bytes()
        assert hashlib.sha256(buf).hexdigest()==sha
        stream=buf.decode().strip()
        assert stream.startswith('parse(') and stream.endswith(f',{i})')
        z=json.loads(stream[6:-3])['data']['SEABED CONSTRUCTOR']
        a=pd.DataFrame(z,columns=['time','lat','lon','b','kts'])
        a['utc']=pd.to_datetime(a.time)
        assert a.utc.is_monotonic_increasing and a.utc.is_unique
        a['leg']=i
        a['dt']=a.utc.diff().dt.total_seconds()/3600.
        data.append(a)
    q=pd.concat(data,ignore_index=True)
    assert q.utc.is_unique
    return q
def depth_grid(lon,lat):
    file=next((ROOT.parent/'phase2').glob('*150m*tif'))
    out={}
    with rasterio.open(file) as ds:
        x,y=Transformer.from_crs(4326,ds.crs,always_xy=True).transform(lon,lat)
        if ds.bounds.left<=x<=ds.bounds.right and ds.bounds.bottom<=y<=ds.bounds.top:
            i,j=ds.index(x,y)
            g=-ds.read(1,window=rasterio.windows.Window(j-14,i-14,29,29),masked=True).filled(np.nan)
            out['ga_cell_m']=g[14,14]
            for n in [1,3,9]:
                a=g[14-n:15+n,14-n:15+n]
                if np.isfinite(a).any():
                    out[f'ga_med{n}']=np.nanmedian(a)
                    out[f'ga_min{n}']=np.nanmin(a)
                    out[f'ga_max{n}']=np.nanmax(a)
    for field in ['srtm','noaa','srtm1']:
        p=terrain.CACHE/(field+'.nc')
        if not p.exists():terrain.depth(field)
        with Dataset(str(p)) as ds:
            x,y,z=[np.asarray(ds[k][:])for k in ['longitude','latitude','altitude' if field=='srtm1' else 'z']]
            assert hashlib.sha256(z.tobytes()).hexdigest()==terrain.SHA[field]
        out[field]=-float(RegularGridInterpolator((y,x),z,bounds_error=False)([[lat,lon]])[0])
    return out
def tests():
    a=ships()
    print(a.groupby('leg').agg(n=('utc','size'),first=('utc','min'),last=('utc','max'),max_dt=('dt','max')).to_string())
    positions=[];near=[]
    for tag,n,x,y,dep,zone,photo,leg in CASES:
        for z in ([45,46,47] if n==2 else [zone]):
            lon,lat=Transformer.from_crs(32700+z,4326,always_xy=True).transform(x,y)
            p=dict(tag=tag,n=n,x=x,y=y,reported=dep,zone=z,baseline=(zone==z and not tag.endswith('b')),lon=lon,lat=lat,
                   valid=-80<=lat<=0)
            positions.append(p)
            if not p['valid']:continue
            p.update(depth_grid(lon,lat))
            if lon>80 and lon<105 and lat>-42:
                q=sh.Point(*base.xy(lon,lat))
                for key,obj in [('week',cov('OI18')),('blue',o.shape()),('filtered',o.shape('filled'))]:
                    p[key]=q.distance(obj.boundary)*(1 if obj.covers(q) else -1)
                sp,r=arc.offset(np.array([lon]),np.array([lat]))
                p.update(arc_s=sp[0],r_nm=r[0])
            d=G.inv(a.lon.values,a.lat.values,np.full(len(a),lon),np.full(len(a),lat))[2]*.001
            u=a.assign(km=d)
            k=u[u.leg==leg]
            p['leg_near']=k.km.min()
            day=k.utc.dt.strftime('%Y-%m-%d')==photo
            if photo:p['day_near']=k[day].km.min()
            if not p['baseline']:continue
            cases=[('voyage',k),('whole2018',u)]
            if n==2:cases.append(('through_report',k[k.utc<pd.Timestamp('2018-02-05T00Z')]))
            if photo:
                cases.append(('same_date',k[day]))
                t0=pd.Timestamp(photo,tz='UTC')
                cases.append(('plusminus1',k[(k.utc>=t0-pd.Timedelta('1D'))&(k.utc<t0+pd.Timedelta('2D'))]))
            for key,t in cases:
                v=t.loc[t.km.idxmin()]
                near.append(dict(tag=tag,window=key,count=len(t),near_km=v.km,nearest=v.utc,near_kts=v.kts,
                         max_gap_hr=t.dt.max(),km1=sum(t.km<=1),km2=sum(t.km<=2),km5=sum(t.km<=5),km10=sum(t.km<=10)))
    z=pd.DataFrame(positions)
    d=pd.DataFrame(near)
    z.to_csv(ROOT/'geological.csv',index=False,float_format='%.7f')
    d.to_csv(ROOT/'encounters.csv',index=False,float_format='%.6f')
    print(z[['tag','zone','lon','lat','valid','reported','ga_cell_m','srtm','noaa','srtm1','week','blue','leg_near','day_near']].round(2).to_string(index=False))
if __name__=='__main__':tests()
