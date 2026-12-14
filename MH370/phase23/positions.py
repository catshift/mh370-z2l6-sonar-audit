"""Independent reference positions from pre-2026 public data, before opening the light band at them."""
from collect import *
sys.path[:0]=[str(D.parent/'phase18'),str(D.parent/'phase8')]
import numpy as np
import orbit as o
import datetime as dt
from scipy.optimize import brentq
from scipy.interpolate import RegularGridInterpolator
from field import pressure
from functools import lru_cache
from pyproj import Geod
import rasterio
from dataclasses import dataclass
G=Geod(ellps='WGS84')
T0=68137.18
BEGIN=18*3600+54*60+2.7
END=18*3600+59*60+43.1
KTS=1852./3600
epoch,sat=min(o.elements(),key=lambda k:abs(k[0]-o.ordinal(o.EPOCH[7])))
def rv(t):
    date=o.EPOCH[7]+dt.timedelta(seconds=t-T0)
    return o.coord(date,sat)
def normal(a,t):
    v,w=rv(t)
    return (a-v)@w
ZERO=normal(o.ecef(*o.L0,0.),T0)
@lru_cache(None)
def atmos():
    with np.load(D.parent/'phase8'/'.cache'/'era8.npz') as f:
        return RegularGridInterpolator((f['hours'],np.log(f['p']),f['y'],f['x']),f['z'])
def height(x,y,t,fl):
    a=atmos()([(t-64800.)/3600,np.log(pressure(fl)),y,x])[0]/9.80665
    return a/(1-a/6371000)*.001
def calctime(p):
    # p(t) returns longitude, latitude and FL in hundreds of feet.
    def offset(t):
        x,y,fl=p(t)
        z=height(x,y,t,fl)
        return normal(o.ecef(x,y,z),t)-ZERO
    if offset(BEGIN)*offset(END)>0:return None
    return brentq(offset,BEGIN,END,xtol=1.e-5)
def location(p,t):
    x,y,fl=p(t)
    h=height(x,y,t,fl)
    v,_=rv(t)
    a=o.ecef(x,y,h)
    u=a-v
    d=brentq(lambda r:o.geo(a+r*u)[2],-.0001,.05)
    px,py,_=o.geo(a+d*u)
    az,zen=o.polar(o.ecef(px,py,0.),v)
    return dict(sec=t,utc=str(dt.timedelta(seconds=round(t,3))),lon=x,lat=y,fl=fl,height=h,
                ground_x=px,ground_y=py,parallax=o.geod(x,y,px,py),zenith=zen,to_sat=az)
def flights():
    with zipfile.ZipFile(CACHE/'Caption-SIOtraffic.zip') as z:
        a=pd.read_csv(z.open('listFlights.csv'),encoding='latin1').set_index('Ident')
        for i in z.namelist():
            if not i.startswith('csv/') or not i.endswith('.csv'):continue
            key=i[4:-4]
            q=pd.read_csv(z.open(i)).sort_values('time')
            q=q.drop_duplicates('time')
            q['anchor']=q.type.str.startswith(('FlightAware ADS-B','Aus ATC'))
            yield key,a.loc[key,'type'],q
def itertrack(q,fl):
    def p(t):
        # FlightAware supplies points approximately every minute. Linear within each short interval.
        return np.interp(t,q.time,q.lon),np.interp(t,q.time,q.lat),fl
    return p
def drift(row,course=None,gs=None,fl=None):
    if course is None:course=row.course
    if gs is None:gs=row.GS
    if fl is None:fl=row.alt/100.
    def p(t):
        lon,lat,_=G.fwd(row.lon,row.lat,course,gs*(t-row.time)*KTS)
        return lon,lat,fl
    return p
def point_info(q,t):
    b=q[q.time<=t]
    c=q[q.time>t]
    d=q[q.anchor]
    a=d[d.time<=t]
    e=d[d.time>t]
    def val(j,k):return j.iloc[-1][k] if len(j) else np.nan
    return dict(src=b.iloc[-1].type,src_next=c.iloc[0].type,
        left_sec=b.iloc[-1].time,right_sec=c.iloc[0].time,
        before_s=t-val(a,'time'),after_s=val(e.iloc[::-1],'time')-t,
        prior=val(a,'type'),next=val(e.iloc[::-1],'type'),
        prior_alt=val(a,'alt'),prior_bearing=val(a,'course'),prior_gs=val(a,'GS'))
def run():
    rows=[];records=[];index=[]
    with rasterio.open(o.files(layers=['sample'])['sample']) as ds:
        for key,typ,q in flights():
            reason='outside pass time'
            if q.time.min()<=BEGIN and q.time.max()>=END:
                temp=q[q.time.between(BEGIN-300,END+300)]
                reason='outside grid'
                if not temp.empty and temp.lat.between(-12.5,13.5).any() and temp.lon.between(80.5,114.5).any():
                    prox=q[(q.alt>15000)&(q.alt<=43000)].copy()
                    prox=prox.iloc[np.argsort(abs(prox.time-T0).to_numpy())]
                    fl=350. if prox.empty else prox.alt.iloc[0]/100.
                    func=itertrack(q,fl)
                    t=calctime(func)
                    reason='outside scan'
                    if t is not None:
                        reason='intercept'
                        pp=location(func,t)
                        r,c=ds.index(pp['ground_x'],pp['ground_y'])
                        sample=int(ds.read(1,window=rasterio.windows.Window(c,r,1,1),boundless=True)[0,0])
                        if not 1<=sample<=4064:reason='no scan sample'
                        info=dict(flight=key,model=typ)
                        rows.append(dict(**info,kind='log',sample=sample,**pp,**point_info(q,t)))
                        for fl1 in [300.,350.,390.]:
                            pos=itertrack(q,fl1)
                            tt=calctime(pos)
                            if tt is not None:rows.append(dict(**info,kind='FL%d'%fl1,sample=sample,**location(pos,tt)))
                        # Extrapolation from the last actual ADS-B positions; independent of any estimated records.
                        g=q[(q.time<t)&(q.time>=t-1900)&(q.alt>15000)&q.GS.between(300,620)&q.course.notna()
                              &q.type.str.startswith('FlightAware ADS-B')]
                        for ii in [-1,-2,-3,-4,-5,-6,-7]:
                            if len(g)<-ii:break
                            r=g.iloc[ii]
                            h=drift(r)
                            tc=calctime(h)
                            if tc is None:continue
                            rows.append(dict(**info,kind=f'project{-ii}',sample=sample,**location(h,tc),
                                         from_t=r.time,from_x=r.lon,from_y=r.lat,from_course=r.course,from_speed=r.GS))
                        anchors=q[q.anchor&(abs(q.time-t)<=3600)]
                        records.append(anchors.assign(flight=key))
            index.append(dict(flight=key,model=typ,n=len(q),first=q.time.min(),last=q.time.max(),reason=reason))
    a=pd.DataFrame(rows)
    pd.DataFrame(index).to_csv(D/'screening.csv',index=False)
    a.to_csv(D/'positions.csv',index=False,float_format='%.10f')
    pd.concat(records).to_csv(D/'anchors.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    print(a[a.kind.isin(['log','project1'])][['flight','model','kind','sample','sec','fl','ground_x','ground_y','parallax','before_s','after_s','src']].round(4).to_string(index=False))
if __name__=='__main__':run()
