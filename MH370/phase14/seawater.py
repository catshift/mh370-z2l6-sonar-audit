"""2014-03-08 BRAN2020 daily mean water properties along geodesic transects.
A check of effective-speed assumptions only, not a propagation or detection model.
"""
from arrival import *
import netCDF4
sys.path.insert(0,str(CACHE/'pkg'))
import gsw
from scipy.ndimage import map_coordinates
URL={"temp.nc":"https://thredds.nci.org.au/thredds/ncss/grid/gb6/BRAN/BRAN2020/daily/ocean_temp_2014_03.nc?var=temp&horizStride=4&timeStride=1&north=-8&south=-45&west=70&east=116&time_start=2014-03-08T12:00:00Z&time_end=2014-03-08T12:00:00Z&accept=netcdf4","salt.nc":"https://thredds.nci.org.au/thredds/ncss/grid/gb6/BRAN/BRAN2020/daily/ocean_salt_2014_03.nc?var=salt&horizStride=4&timeStride=1&north=-8&south=-45&west=70&east=116&time_start=2014-03-08T12:00:00Z&time_end=2014-03-08T12:00:00Z&accept=netcdf4"}
HASH={'temp':'fd2cb6cbc518d499c50810a1dc95717a1822ea3261a4d346a5b77c026590aa71',
      'salt':'1b78ced82011916f49430ea5cafe6ac1bf02b6410d794698e7a5ede3876dbe58'}
def profile(k):
    f=CACHE/(k+'.nc')
    if not f.is_file():
        r=requests.get(URL[f.name],timeout=180);r.raise_for_status()
        f.write_bytes(r.content)
    with netCDF4.Dataset(str(f)) as ds:
        d=netCDF4.num2date(ds['Time'][0],ds['Time'].units)
        assert str(d)=='2014-03-08 12:00:00'
        z,y,x=[np.asarray(ds[key][:])for key in ['st_ocean','yt_ocean','xt_ocean']]
        a=np.asarray(ds[k][0].filled(-7777),'<f4')
        assert hashlib.sha256(a.tobytes()).hexdigest()==HASH[k]
        a[a==-7777]=np.nan
    return a,z,y,x
@lru_cache(None)
def speed():
    t,z,y,x=profile('temp')
    a,z1,y1,x1=profile('salt')
    assert all(np.array_equal(i,j) for i,j in [(x,x1),(y,y1),(z,z1)])
    la=y[None,:,None];lon=x[None,None,:];depth=z[:,None,None]
    p=gsw.p_from_z(-depth,la)
    s=gsw.SA_from_SP(a,p,lon,la)
    ct=gsw.CT_from_pt(s,t)
    v=gsw.sound_speed(s,ct,p)
    assert np.nanmin(v)>1400 and np.nanmax(v)<1600
    return v,z,y,x
def path(b,d,n=450,site=SITE):
    mid=(np.arange(n)+.5)/n
    xx,yy=GEOD.fwd(np.full(n,site[0]),np.full(n,site[1]),np.full(n,b),mid*d)[:2]
    v,z,y,x=speed()
    r=(xx-x[0])/(x[1]-x[0]);t=(yy-y[0])/(y[1]-y[0])
    assert r.min()>0 and t.min()>0 and r.max()<len(x)-1 and t.max()<len(y)-1
    mask=np.isfinite(v)
    # Bilinear where >=50% of support wet, else keep missing.
    def sample(arr):
        return np.array([map_coordinates(a,np.array([t,r]),order=1,cval=0.) for a in arr])
    support=sample(mask.astype(float))
    data=sample(np.nan_to_num(v))/np.maximum(.0001,support)
    data[support<.5]=np.nan
    assert np.isfinite(data[0]).all()
    lowest=np.nanmin(data,axis=0)
    upper=np.nanmax(data,axis=0)
    depths=z[np.nanargmin(data,axis=0)]
    out=dict(axis=lowest,surface=data[0],fastest=upper)
    for target in (500.,1000.,1500.):
        a=data[abs(z-target).argmin()]
        if np.isfinite(a).mean()>.6:
            known=np.isfinite(a)
            out['z'+str(int(target))]=np.interp(mid,mid[known],a[known])
            out['wet'+str(int(target))]=known.astype(float)
    return pd.DataFrame(dict(frac=mid,lon=xx,lat=yy,depth_min=depths,**out))
def main():
    d=pd.read_csv(ROOT/'arrivals.csv')
    rows=[];traces=[]
    for p in d[d['s'].notna()&(d.source=='Table1')].itertuples():
        for angle in [-3,-1,0,1,3]:
            for ft in FTS:
                distance,s,x=cross(p.bearing+angle,ft)
                if not np.isfinite(distance):continue
                t=path(p.bearing+angle,distance)
                if angle==0 and ft==20000:
                    tr=t.copy();tr['tag']=p.tag;traces.append(tr)
                row=dict(tag=p.tag,angle=angle,ft=ft,bearing=p.bearing,s=s,range_km=distance/1000.,
                         local_max=t.fastest.max(),local_min=t.axis.min(),depth50=t.depth_min.median())
                for k in t.columns[4:]:
                    if k.startswith('wet'):
                        row[k]=t[k].mean()
                    else:
                        sec=distance*np.mean(1/t[k])
                        row['c_'+k]=distance/sec
                        row['delay_'+k]=p.t-T0-sec
                rows.append(row)
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'water.csv',index=False,float_format='%.6f')
    pd.concat(traces,ignore_index=True).to_csv(ROOT/'sections.csv.gz',index=False,float_format='%.5f',compression=dict(method='gzip',mtime=0))
    print(a.query('ft==20000 and angle==0 and bearing in [268.24,260.41,306.18,253.66,303.28]')[['bearing','c_axis','c_z1000','c_surface','c_fastest','local_max','depth50','delay_axis','delay_fastest']].round(2).to_string(index=False))
if __name__=='__main__':main()
