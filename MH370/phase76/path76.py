"""Use identical end-path restrictions for the new geographic examples."""
from pathlib import Path
import sys
P76=Path(__file__).resolve().parent;ROOT=P76.parent
sys.path.insert(0,str(ROOT/'phase63'))
from angles import *
def run():
    m=pd.read_csv(ROOT/'phase82'/'map_8d6efa424.csv')
    d=m[m.id.str.startswith(('segment','T0'))|m.id.isin(['T10','B0013','B0006','B0007','M04','Go-0005'])][['id','x','y']].copy()
    d=d.rename(columns={'x':'lon','y':'lat'})
    d['south']=-d.lat
    rows=[];bounds=[]
    d['res20']=co.link(co.T1,d.lon.to_numpy(),d.lat.to_numpy(),6.096,0.,0.)[0]-18400.
    for v in d.itertuples(index=False):
        for mode in MODES:
            for kt,extra,avg in SETTINGS:
                for cap in [6.096,12.192]:
                    ans=envelope(v.lon,v.lat,mode,kt,extra,avg,cap)
                    bounds.append(dict(**v._asdict(),mode=mode,kt=kt,extra=extra,avg=avg,hmax=cap,**ans))
    pd.DataFrame(bounds).to_csv(P76/'directions.csv',index=False,float_format='%.8f')
    with cf.ThreadPoolExecutor(4) as pool:
        for result in pool.map(single,d.itertuples(index=False)):
            rows.extend(result)
            print(result[0]['id'],flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(P76/'paths.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    print(a.query("group=='south11'")[['id','best','passed1','passed2','smallest1','smallest2']].round(3).to_string(index=False))
if __name__=='__main__':run()
