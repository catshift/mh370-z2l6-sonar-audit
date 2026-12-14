"""Parse native NOAA ICOADS R3.1.0 March 2014, core and ICOADS attachment."""
from retrieve import *
import numpy as np
import pandas as pd
from pyproj import Geod
from collections import Counter
G=Geod(ellps='WGS84')
X=94.12879
Y=5.36613
TIME=(7-1)*24+18+55/60.+37.18/3600.
def geod(x,y,u,v):return G.inv(*np.broadcast_arrays(x,y,u,v))[2]*.001
def val(line,i,n=1):
    s=line[i:i+n].strip()
    if s:return int(s)
    return np.nan
def save(a,f):
    kw=dict(compression=dict(method='gzip',mtime=0)) if f.endswith('.gz') else {}
    a.to_csv(D/f,index=False,float_format='%.10g',**kw)
def parse():
    with OUT.open('rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
        assert digest=='927d360ed0bbdeb9fe3d2d0d3eb8dbcb28a4365e66ea685461f68173b51bdf86'
    rows=[]
    status=Counter()
    with gzip.open(OUT,'rb') as f:
        for k,line in enumerate(f):
            status['lines']+=1
            if line[:6]!=b'2014 3':
                status['missing_date_or_link']+=1
                continue
            if line[108:112]!=b' 165':
                status['no_ICOADS_attachment']+=1
                continue
            status['dated_ICOADS']+=1
            x=val(line,17,6)*.01
            y=val(line,12,5)*.01
            if not (75<=x<=113 and -47<=y<=16): continue
            day=val(line,6,2)
            hr=val(line,8,4)*.01
            t=(day-1.)*24.+hr
            raw_id=line[34:43].strip().decode('latin1')
            rows.append(dict(row=k+1,day=day,hour=hr,time=t,lat=y,lon=x,im=val(line,23,2),
                ti=val(line,26),li=val(line,27),ds=val(line,28),vs=val(line,29),ii=val(line,32,2),ident=raw_id,
                deck=val(line,118,3),sid=val(line,121,3),pt=val(line,124,2),dups=val(line,126,2),
                track=val(line,129)))
    a=pd.DataFrame(rows)
    a['km']=geod(a.lon,a.lat,X,Y)
    a['hours']=a.time-TIME
    a['ship']=a.pt.isin([1,2,3,4,5])
    a['anonymous']=a.ident.isin(['','SHIP','SHIPS','UNKNOWN','MASKSTID','9V','MASK','MASKSTID1'])|(a.ident.str.len()<3)|a.ii.isin([0,2])
    assert a.hour.dropna().between(0,24).all() and a.day.dropna().between(1,31).all()
    status.update(dict(domain=len(a),domain_ships=a.ship.sum(),domain_unknown_time=a.time.isna().sum()))
    print(status)
    print(pd.crosstab(a.pt,a.ship).to_string())
    save(pd.DataFrame([status]),'counts.csv')
    save(a[(a.km<=900)|a.ship].copy(),'geographic.csv.gz')
    print(a[a.hours.abs()<=24].nsmallest(8,'km')[['row','day','hour','lat','lon','ident','pt','ds','vs','li','km','hours']].round(3).to_string(index=False))
    print(a[a.ship&(a.hours.abs()<=24)].nsmallest(8,'km')[['row','day','hour','lat','lon','ident','pt','ds','vs','li','km','hours']].round(3).to_string(index=False))
    return a
def compare(a):
    z=[]
    for h in [3,6,12,24,72,744]:
        for radius in [10,22,50,100,250,500]:
            m=a[(a.km<=radius)&(a.hours.abs()<=h)]
            for label,sel in [('all',m),('ship',m[m.ship]),('buoy',m[m.pt.isin([6,7])])]:
                z.append(dict(radius=radius,hours=h,group=label,reports=len(sel),distinct=sel.loc[~sel.anonymous,'ident'].nunique(),
                              closest=sel.km.min(),unknown=sel.anonymous.sum()))
    save(pd.DataFrame(z),'neighbourhood.csv')
if __name__=='__main__':
    a=parse() if 'tables' not in sys.argv else pd.read_csv(D/'geographic.csv.gz')
    compare(a)
