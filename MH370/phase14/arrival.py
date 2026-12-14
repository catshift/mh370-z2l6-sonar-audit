"""Published signal times & bearings vs MH370 timing arcs.
Only public civil-accident reports, no attribution to any particular source.
"""
from pathlib import Path
import sys,hashlib,re,json
import numpy as np,pandas as pd,requests,pymupdf
from scipy.optimize import brentq,minimize_scalar
from scipy.spatial import cKDTree
from functools import lru_cache
from itertools import product
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase10'))
from regions import GEOD,arc,base
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
URL='https://www.nature.com/articles/s41598-024-60529-1.pdf'
SHA='b4f8f37ad1577a0f4726e6acdbfeea295b89197c88fac4ab5546d80bd9eb9db4'
T0=19*60+29.416;T2=19*60+37.443
SITE=(114.1,-34.9)
FTS=[-1,0,20000,40000]
C0=1500.
CVAL=[1430.,1486.,C0,1570.]
def paper():
    f=CACHE/'nature.pdf'
    if not f.is_file():
        r=requests.get(URL,timeout=120);r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==SHA
        f.write_bytes(r.content)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA
    with pymupdf.open(f) as doc:
        pages={i:' '.join(doc[i-1].get_text().split()) for i in [9,13,14]}
    assert '00:52 UTC at H01W' in pages[9] and '00:54 UTC' in pages[13] and '00:54:30 UTC' in pages[14]
    rows=re.findall(r'00:(\d\d):(\d\d)\s+([0-9.]+)◦\s+([-−+0-9.]+|–)',pages[14].split('Time (UTC)')[-1])
    assert len(rows)==19
    ans=[]
    for m,s,b,w in rows:
        sec=int(m)*60+int(s)
        ans.append(dict(tag='k'+m+s+'_'+b.replace('.',''),utc='00:'+m+':'+s,t=sec,bearing=float(b),
                        reported_min=np.nan if w=='–' else float(w.replace('−','-')),source='Table1'))
    d=pd.DataFrame(ans).sort_values(['t','bearing']).reset_index(drop=True)
    extra=pd.DataFrame([dict(tag=tag,utc='%02d:%02d:%02d'%(s//3600,s//60%60,s%60),t=s,bearing=b,reported_min=np.nan,source=k)
       for tag,s,b,k in [('text',3120,306.,'p9'),('method',3240,306.18,'p13'),('east',3120,57.,'Table1Caption'),('late',5690,301.6,'Curtin_2014')]])
    out=pd.concat([d,extra],ignore_index=True)
    out.to_csv(ROOT/'published.csv',index=False)
    return out
def published():
    return pd.read_csv(ROOT/'published.csv')
def bearing(x,y,site=SITE):
    x,y=np.broadcast_arrays(np.asarray(x),np.asarray(y))
    u,v=site
    if x.ndim==0:
        a,_,d=GEOD.inv(u,v,float(x),float(y))
    else:
        a,_,d=GEOD.inv(np.full(x.shape,u),np.full(x.shape,v),x,y)
    return a%360,d
@lru_cache(None)
def nodes(ft):
    # Dense physical points, with interpolation of BTO longitude on a coarser mesh.
    z=np.arange(5100,43551)*.001
    if ft<0:
        x=arc.arc(z)
    else:
        s=np.arange(510,4357)*.01
        a=np.array([brentq(lambda x:base.error(x,-v,ft),60.,119.) for v in s])
        x=np.interp(z,s,a)
        assert np.max(abs(base.error(x[::5],-z[::5],np.full_like(z[::5],ft))))<.025
    return z,x
@lru_cache(None)
def rays(ft,site=SITE):
    s,x=nodes(ft)
    a,d=bearing(x,-s,site)
    assert (np.diff(a)<0).all()
    return tuple(v[::-1] for v in [a,d,s,x])
def cross(b,ft=20000,site=SITE):
    a,d,s,x=rays(ft,site)
    return tuple(np.interp(b,a,y,left=np.nan,right=np.nan) for y in [d,s,x])
def controls():
    # Late event, independent Cape Leeuwin bearing and initial two- and final three-site inversions from ATSB.
    rows=[]
    for name,lon,lat,t in [('Curtin2',77.22,-5.93,np.nan),('Curtin3',69.31,2.11,1513.3)]:
        b,d=bearing(lon,lat)
        for c in [1430.,1486.,1486.2,1500.,1570.]:
            rows.append(dict(case=name,lon=lon,lat=lat,bearing=b,deg_resid=b-301.6,distance=d/1000.,
                 c=c,observed=5690,t0=5690-d/c,dt=5690-d/c-t,needed_speed=d/(5690-t)))
    pd.DataFrame(rows).to_csv(ROOT/'late_check.csv',index=False,float_format='%.6f')
def arcs(obs):
    ans=[]
    for ft,dx,dy,dt in product(FTS,[0.,-.05,.05],[0.,-.05,.05],[0.,1.,-1.,3.,-3.]):
        site=(SITE[0]+dx,SITE[1]+dy)
        values=cross(obs.bearing.values+dt,ft,site)
        for c in CVAL:
            q=obs.copy()
            q[['ft','lon_shift','lat_shift','angle_shift','c']]=(ft,dx,dy,dt,c)
            q['range_km']=values[0]/1000.;q['s']=values[1];q['lon']=values[2]
            q['origin_s']=q.t-values[0]/c
            q['delay_min']=(q.origin_s-T0)/60.
            q['delta_min']=q.delay_min-q.reported_min
            q['speed0']=values[0]/(q.t-T0)
            ans.append(q)
    a=pd.concat(ans,ignore_index=True)
    a.to_csv(ROOT/'arc_tests.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    p=a.query("ft==20000 and c==1500 and lon_shift==0 and lat_shift==0 and angle_shift==0").copy()
    for u,d in [('one',1.),('three',3.)]:
        for k,y in [('all',a),('close',a[a.c.isin([1486.,1500.])])]:
            x=y[y.angle_shift.abs()<=d].groupby('tag').delay_min.agg(['min','max','count'])
            p[k+'_'+u+'_low']=p.tag.map(x['min'])-5./60.
            p[k+'_'+u+'_high']=p.tag.map(x['max'])+5./60.
            p[k+'_'+u+'_n']=p.tag.map(x['count'])
    p.to_csv(ROOT/'arrivals.csv',index=False,float_format='%.6f')
    print(p[['utc','bearing','s','lon','range_km','delay_min','reported_min','speed0']].round(2).to_string(index=False))
    return a
if __name__=='__main__':
    p=paper();controls();arcs(p)
