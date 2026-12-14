"""Independent solar bearing at published scene centres via the JPL Horizons Observer API. Serial requests."""
from orbits import *
from hashlib import sha256
import pandas as pd,json,requests,time
def url(x,y):
    opts=dict(COMMAND='10',OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='OBSERVER',CENTER='coord@399',
              COORD_TYPE='GEODETIC',SITE_COORD=f'{x:.9f},{y:.9f},0',QUANTITIES='4',
              START_TIME='2014-03-23 04:06:00',STOP_TIME='2014-03-23 04:12:00',STEP_SIZE='1 m',
              APPARENT='AIRLESS',CSV_FORMAT='YES',EXTRA_PREC='YES')
    return 'https://ssd.jpl.nasa.gov/api/horizons.api?format=json&'+urlencode({k:"'"+v+"'" for k,v in opts.items()})
def run():
    d=pd.read_csv(HERE/'passes.csv')
    v=d[(d.tle==20140331)&(d.off<20)]
    records=[]
    for q in v.itertuples():
        src=url(q.x,q.y);p=a.CACHE/f'jpl{q.scene}.body'
        if not p.exists():
            if 'fetch' not in sys.argv:raise FileNotFoundError(src)
            r=requests.get(src,timeout=70);r.raise_for_status()
            if '$$SOE' not in r.text:raise ValueError(r.text[:260])
            p.write_bytes(r.content)
            time.sleep(.5)
        raw=p.read_bytes()
        payload=json.loads(raw)['result']
        for line in payload.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines():
            vals=[s.strip() for s in line.split(',')]
            stamp=pd.to_datetime(vals[0],format='%Y-%b-%d %H:%M')
            records.append(dict(scene=q.scene,time=stamp,az=float(vals[3]),elev=float(vals[4]),url=src,sha256=sha256(raw).hexdigest()))
    g=pd.DataFrame(records)
    assert len(g)==28
    print(g[g.time.dt.minute==9][['scene','az','elev']].to_string(index=False))
    g.to_csv(HERE/'horizons.csv',index=False,float_format='%.9f')
if __name__=='__main__':run()
