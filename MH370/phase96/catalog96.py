"""Public USGS ComCat hypocentres, selected before downloading their waveforms."""
from pathlib import Path
import sys,json
P96=Path(__file__).resolve().parent;C96=P96/'.cache';C96.mkdir(exist_ok=True)
sys.path.insert(0,str(P96.parent/'phase93'))
from geometry93 import *
def catalog():
    url='https://earthquake.usgs.gov/fdsnws/event/1/query'
    params=dict(format='geojson',starttime='2014-01-13',endtime='2015-02-07',minlatitude=-44,maxlatitude=-20,
           minlongitude=82,maxlongitude=106,minmagnitude=4,maxdepth=60,eventtype='earthquake',orderby='time-asc')
    p=C96/'events.json'
    req=requests.Request('GET',url,params=params).prepare().url
    if not p.exists():
        r=requests.get(req,timeout=(10,90));r.raise_for_status();p.write_bytes(r.content)
    j=json.loads(p.read_bytes())
    a=pd.read_csv(P/'actual.csv.gz').query('group=="timing"')
    rows=[]
    for s in j['features']:
        x,y,z=s['geometry']['coordinates'][:3]
        b=s['properties']
        k=sphere(a.x.values,a.y.values,x,y)
        rows.append(dict(id=s['id'],utc=pd.Timestamp(b['time'],unit='ms',tz='UTC').isoformat(),mag=b['mag'],scale=b['magType'],
            lon=x,lat=y,depth_km=z,arc_km=k.min(),arc_y=a.y.values[k.argmin()],place=b['place'],source=b['url']))
    d=pd.DataFrame(rows).sort_values('arc_km')
    pd.DataFrame([dict(url=req,count=len(d),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size)]).to_csv(P96/'source.csv',index=False)
    d.to_csv(P96/'events.csv',index=False,float_format='%.10g')
    print('events',len(d),len(d[d.mag>=4.5]))
    print(d[['id','utc','mag','lon','lat','depth_km','arc_km']].head(12).round(2).to_string(index=False))
    print(d.nlargest(4,'mag')[['id','mag','arc_km']].round(2).to_string(index=False))
if __name__=='__main__':catalog()
