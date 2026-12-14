"""Recover ERA5 geopotential profiles for the three reported acquisition times.
Reuse the block-level ARCO decoder checked in phase 8, except for slice coordinates.
"""
from orbit import *
from concurrent.futures import ThreadPoolExecutor
from scipy.interpolate import RegularGridInterpolator
import json
sys.path.insert(0,str(HOME.parent/'phase8'))
import era
from field import pressure
CTR={2:(82.67,13.19),6:(111.09,17.93),7:(94.21,5.354)}
PRES=[150,175,200,225,250,300,350]
def slice_at(k):
    meta=era.readmeta()
    m,_,_,ip,_,_=meta
    x,y=CTR[k]
    ix=np.arange(round(x*4)-3,round(x*4)+4)
    iy=np.arange(round((90-y)*4)-3,round((90-y)*4)+4)
    return m,ix,iy,ip[:len(PRES)],ix*.25,90-iy*.25
def build():
    grids={k:slice_at(k) for k in EPOCH}
    def get(key):
        k,hr=key
        meta=grids[k]
        v=EPOCH[k].replace(minute=0,second=0,microsecond=0)+dt.timedelta(hours=hr)
        t=int((v-era.UTC).total_seconds()/3600)
        cache=CACHE/f'geopot_{k}_{hr}.npz'
        if not cache.exists():
            a,q=era.subset(t,'z',meta)
            np.savez_compressed(cache,a=a,meta=json.dumps(q))
        r=np.load(cache)
        a=r['a'];s=json.loads(str(r['meta']))
        assert era.sha(a.tobytes())==s['sha256_le_float32']
        if k==7:
            q=np.load(era.CACHE/'era8.npz')
            assert np.array_equal(q['z'][t+1,:len(PRES)][:,meta[2]-(90-14)*4,:][:,:,meta[1]-74*4],a)
        p,i,j=np.indices(a.shape).reshape(3,-1)
        return s,pd.DataFrame(dict(day=k,hr=hr,p=np.array(PRES)[p],x=meta[4][j],y=meta[5][i],z=a.ravel()))
    with ThreadPoolExecutor(3) as pool:
        out=list(pool.map(get,[(k,h) for k in EPOCH for h in (0,1)]))
    store_csv(pd.DataFrame([s for s,_ in out]),'weather_sources.csv')
    store_csv(pd.concat([q for _,q in out]),'weather.csv.gz','%.10g')
def estimate(k,d,fl):
    q=d[d.day==k].sort_values(['hr','p','y','x'])
    vals=q.z.to_numpy().reshape(2,len(PRES),7,7)
    interp=RegularGridInterpolator(([0.,1.],np.log(PRES),sorted(q.y.unique()),sorted(q.x.unique())),vals)
    u=EPOCH[k];lag=(u.minute*60+u.second+u.microsecond*1.e-6)/3600
    x,y=CTR[k]
    z=interp([lag,np.log(pressure(fl)),y,x])[0]
    h=z/9.80665
    return h/(1-h/6371000)*.001
def run():
    if 'download' in sys.argv:build()
    d=pd.read_csv(HOME/'weather.csv.gz')
    p=pd.read_csv(HOME/'positives.csv')
    rows=[]
    for k,t in EPOCH.items():
        ep,sat=min(elements(),key=lambda r:abs(r[0]-ordinal(t)))
        loc,_=coord(t,sat)
        r=p[(p.id.str.slice(11,13).astype(int)==k)&(p.inner==3)].iloc[0]
        org=L0 if k==7 else (r.x,r.y)
        def fit(h):
            xy=point(org,loc,h)
            if k==7:return geod(*L1,*xy)
            if k==6:return line_dist(*xy)['cross_km']
            return np.nan
        if k!=2:
            b=minimize_scalar(fit,bounds=(7.,14.),method='bounded')
            nearest=b.x
            near_fl=brentq(lambda f:estimate(k,d,f)-nearest,280.,430.)
        else: nearest,near_fl=np.nan,np.nan
        for f in (300.,320.,330.,350.,360.,370.,380.,390.,400.,410.):
            h=estimate(k,d,f)
            x,y=point(org,loc,h)
            rows.append(dict(day=k,fl=f,tle=ep,p_hpa=pressure(f),h_km=h,lon=x,lat=y,
                         offset_km=geod(*org,x,y),miss_km=fit(h),match_h=nearest,match_fl=near_fl))
    z=pd.DataFrame(rows)
    store_csv(z,'heights.csv')
    print(z[z.fl.isin([350,370,380,390])].round(6).to_string(index=False))
if __name__=='__main__':run()
