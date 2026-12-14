"""Check actual access intervals, as distinct from the description of the parent data family."""
from service import *
import pandas as pd, numpy as np
def products():
    for x in a.js('org0')['results']:
        if x['owner']!='Global_Fishing_Watch' or x.get('access')!='public':continue
        if x['type']!='Image Service' or '4Wings' not in x['title']:continue
        link=x['url'];assert link.startswith('https://tiledimageservices') and link.endswith('/ImageServer')
        yield link.split('/')[-2],x
def requests():
    for name,x in products():
        if x['id']==ID:continue
        yield name,x['url']+'?f=json'
        if 'presence' in name:yield name+'_times',x['url']+'/slices?f=json'
def study():
    rows=[]
    for key,q in products():
        try:
            v=a.js('service' if q['id']==ID else key)
            lo,hi=v['timeInfo']['timeExtent'];lo=pd.to_datetime(lo,unit='ms');hi=pd.to_datetime(hi,unit='ms')
        except Exception:print('missing',key);continue
        z=dict(name=key,id=q['id'],pixel=v['pixelSizeX'],begin=lo,end=hi,access=v['access'],analysis=v.get('allowAnalysis'),link=q['url'])
        if 'presence' in key:
            sv=a.js('slices' if q['id']==ID else key+'_times')['slices']
            vals=[]
            for rec in sv:
                d=rec['multidimensionalDefinition'][0]
                span=np.atleast_1d(d['values'][0])
                vals.append(dict(sliceId=rec['sliceId'],date=pd.to_datetime(span.min(),unit='ms'),stop=pd.to_datetime(span.max(),unit='ms')))
            p=pd.DataFrame(vals)
            assert p.date.min()==lo and p.stop.max()==hi
            p.to_csv(HERE/(key+'.csv'),index=False)
            z.update(count=len(p),unique=p.date.nunique(),march2014=sum((p.date.dt.year==2014)&(p.date.dt.month==3)))
            if 'daily' in key:print('absent',pd.date_range(lo,hi).difference(pd.DatetimeIndex(p.date)).date.tolist()[:12])
        rows.append(z)
    r=pd.DataFrame(rows)
    r.to_csv(HERE/'calendar.csv',index=False)
    print(r[['name','begin','end','pixel','count','march2014']].to_string(index=False))
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(requests()),'available',sys.argv[2:])
    study()
