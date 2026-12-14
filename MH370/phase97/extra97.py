"""Preselected first and third Wednesdays. New backgrounds with no weather-based filtering."""
from pathlib import Path
import sys
P97=Path(__file__).resolve().parent;C97=P97/'.cache';C97.mkdir(exist_ok=True)
sys.path.insert(0,str(P97.parent/'phase96'))
import fetch96 as f
import pandas as pd
def plan():
    for t in pd.date_range('2014-01-13','2015-02-07',freq='W-WED',tz='UTC'):
        if t.day>7 and not 15<=t.day<=21:continue
        for net,s,loc,x,y,fs in f.ST[:3]:
            params=dict(net=net,sta=s,loc=loc,cha='BHZ',starttime=t.strftime('%Y-%m-%dT00:00:00'),endtime=t.strftime('%Y-%m-%dT02:20:00'))
            url=f.requests.Request('GET',f.BASE+'dataselect/1/query',params=params).prepare().url
            day=t.strftime('%Y%m%d')
            yield dict(id=day,day=day,station=s,net=net,loc=loc,fs=fs,begin=t.isoformat(),file=day+'_'+s+'.mseed',url=url)
def main():
    out=[]
    with f.ThreadPoolExecutor(2) as pool:
        for w in pool.map(lambda r:f.get(r,C97),plan()):
            out.append(w)
            if len(out)%3==0:
                print(w['day'],len(out),[v['status'] for v in out[-3:]],flush=True)
                pd.DataFrame(out).to_csv(P97/'stations.csv',index=False)
    assert all(w['status'] for w in out)
if __name__=='__main__':main()
