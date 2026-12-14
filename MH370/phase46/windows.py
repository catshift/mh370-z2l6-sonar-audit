"""Targeted historical elements around the March 2014 search dates of interest."""
from pathlib import Path
import sys
HERE46=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE46.parent/'phase45'))
from satellite import *
a.LOC=HERE46;a.CACHE=HERE46/'.cache';a.CACHE.mkdir(exist_ok=True)
SENSORS={
    'met':[25338,26536,28654,33591,29499,38771,32958,37214,39260,37849],
    'eo':[25994,27424,29107,29108,33492,35931,25063,38337,39574,36036],
    'night':[25991,28054,29522,35951],
    'sar':[31698,32382,36605,38248,38997,39227],
    'optical':[26953,27421,28254,32060,33320,33321,33331,35946,37387,38012,38338,38755,39019]}
def records46():
    import io
    sat=pd.read_csv(io.BytesIO((HERE46.parent/'phase45'/'.cache'/'satcat.body').read_bytes()),low_memory=False).set_index('NORAD_CAT_ID')
    return pd.DataFrame([dict(norad=n,group=k,name=sat.loc[n,'OBJECT_NAME'],launch=sat.loc[n,'LAUNCH_DATE']) for k,j in SENSORS.items() for n in j])
def queries():
    for it in records46().itertuples():
        k='iau'+str(it.norad)
        start,end='2014-02-28','2014-03-12'
        yield k,'https://satchecker.cps.iau.org/tools/get-tle-data/?'+urlencode(dict(id=it.norad,id_type='catalog',start_date_jd=pd.Timestamp(start).to_julian_date(),end_date_jd=pd.Timestamp(end).to_julian_date()))
    yield 'phr38012','https://satchecker.cps.iau.org/tools/get-tle-data/?'+urlencode(dict(id=38012,id_type='catalog',start_date_jd=pd.Timestamp('2014-03-20').to_julian_date(),end_date_jd=pd.Timestamp('2014-03-26').to_julian_date()))
def process():
    out=[]
    t0=pd.Timestamp('2014-03-08 00:19:37')
    for r in records46().itertuples():
        k='iau'+str(r.norad)
        row=dict(norad=r.norad,group=r.group,name=r.name,launch=r.launch)
        try:
            z=records(k)
            e=nearest(r.norad,t0)
            row.update(n=len(z),start=z[0][0],end=z[-1][0],best=e[0],age_h=(t0-e[0]).total_seconds()/3600)
        except Exception as ex:
            print('missing',r.name,type(ex).__name__,str(ex)[:70])
            row.update(n=0)
        out.append(row)
    d=pd.DataFrame(out)
    d.to_csv(HERE46/'sensors.csv',index=False)
    print(len(d),d.n.sum(),(d.n>0).sum())
    print('phr',nearest(38012,pd.Timestamp('2014-03-23 04:09:01'),'phr')[0])
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(queries()),'satchecker',sys.argv[2:])
    process()
