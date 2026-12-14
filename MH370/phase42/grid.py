"""Historical BRAN regional subsets through public NCI THREDDS. Daily grids spanning 15 day windows."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,sys,time,hashlib
import pandas as pd,numpy as np
HERE=Path(__file__).resolve().parent
CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
ROOT='https://thredds.nci.org.au/thredds/ncss/grid/gb6/BRAN/'
CASES={'a12':(20120829,20120920,98,113,-38,-16),
       'b13':(20130708,20130731,98,113,-38,-16),
       'c16':(20160110,20160202,80,112,-51,-29),
       'd23':(20230508,20230530,44,62,-33,-16),
       'e23':(20230821,20230909,55,72,-42,-26)}
def jobs(names,versions=(20,23),depths=(2.5,12.5,17.5)):
    for name in names:
        lo,hi,x,X,y,Y=CASES[name]
        ts=pd.date_range(str(lo),str(hi))
        for _,times in pd.Series(ts).groupby(ts.month):
            start=times.min();stop=times.max()
            for ver in versions:
                for depth in depths:
                    for k in ['u','v']:
                        url=ROOT+f'BRAN20{ver}/daily/ocean_{k}_{start:%Y_%m}.nc?var={k}&horizStride=1&timeStride=1&north={Y}&south={y}&west={x}&east={X}&vertCoord={depth}'
                        url+=f'&time_start={start:%Y-%m-%d}T12:00:00Z&time_end={stop:%Y-%m-%d}T12:00:00Z&accept=netcdf4'
                        yield dict(key=f'{name}_{ver}_{start:%m}_{k}_{depth}',case=name,product=ver,month=start.month,kind=k,depth=depth,url=url)
def path(key):return CACHE/(key+'.nc')
def get(item):
    p=path(item['key']);status=0
    if not p.is_file():
        for attempt in range(4):
            try:
                r=requests.get(item['url'],timeout=(40,220))
                status=r.status_code
                if status in [404,400,403]:break
                r.raise_for_status()
                assert r.content[:3] in [b'CDF',b'\x89HD']
                p.write_bytes(r.content)
                break
            except Exception as e:
                print(item['key'],str(e)[:90],flush=True)
                if attempt<3:time.sleep(4*(attempt+1))
    if p.exists():
        raw=p.read_bytes();size=len(raw);sha=hashlib.sha256(raw).hexdigest();status=200
    else:size=0;sha=''
    print(item['key'],status,size,flush=True)
    return dict(**item,status=status,size=size,sha256=sha)
def main():
    name=sys.argv[1]
    if name=='probe':seq=[j for j in jobs(CASES.keys(),depths=[12.5]) if j['kind']=='u' and j['month']==CASES[j['case']][0]//100%100]
    else:seq=list(jobs(sys.argv[2:],versions=[int(name)]))
    with ThreadPoolExecutor(3) as p:
        results=list(p.map(get,seq))
    pd.DataFrame(results).to_csv(HERE/('grid_'+name+'.csv'),index=False)
if __name__=='__main__':main()
