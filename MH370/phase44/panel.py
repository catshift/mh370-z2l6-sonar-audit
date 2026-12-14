"""Single 2.56-degree field containing the March 2025 search, plus dated validation controls."""
from controls import *
from functools import lru_cache
DATES=pd.date_range('2025-03-01','2025-03-31')
@lru_cache()
def panel_ids(k):
    info=a.js(k+'_times')['slices']
    pairs={pd.to_datetime(r['multidimensionalDefinition'][0]['values'][0],unit='ms'):r['sliceId'] for r in info}
    return pairs
def request_set():
    for d in DATES:yield tile(getday(d),49,106)
    for d in ['2020-03-06','2020-03-07','2020-03-08']:
        for r,c in [(49,106),(34,110),(47,115),(32,107)]:yield tile(getday(d),r,c)
    for k,label in [('fishing_effort_hours_daily_v02','fish'),('sar_detection_daily_matched_v02','match'),('sar_detection_daily_unmatched_v02','unmatch')]:
        ids=panel_ids(k)
        for d in ['2020-03-07','2020-03-08','2025-03-25','2025-03-26']:
            day=pd.Timestamp(d)
            if day not in ids:continue
            sid=ids[day]
            for r,c in ([(49,106),(34,110)] if d.startswith('2020') else [(49,106)]):
                yield f'{label}_{d}_{r}_{c}',byname(k)+f'/tile/7/{r}/{c}?sliceId={sid}'
def check():
    m=raw(a.get('mar25_49_106'))[0]
    q=np.stack([raw(a.get(key(getday(d),49,106)))[0] for d in DATES])
    s=np.nansum(q,axis=0)
    valid=(s>0)|(m>0)
    print('daily positive cells',np.sum(q>0),'monthly pixels',valid.sum(),'combined hours',s.sum(),np.nansum(m))
    print('positive days totals',np.round(np.nansum(q,axis=(1,2)),1))
    print('both,monthly,days',((m>0)&(s>0)).sum(),(m>0).sum(),(s>0).sum())
    for k in dict(request_set()):
        if k.startswith('ais'):continue
        try:
            z,h=raw(a.get(k))
            print(k,np.sum(z>0),round(float(np.nansum(z)),2))
        except Exception as e:print(k,str(e)[:85])
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(request_set()),'panel',sys.argv[2:])
    check()
