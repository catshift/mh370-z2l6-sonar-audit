"""Small-area analysis controls for the time and coordinate axes."""
from decode import *
def byname(contains):
    return next(q['url'] for k,q in products() if k==contains)
def vessel_month(r,c):return 'mar25_'+str(r)+'_'+str(c),byname('vessel_presence_hours_monthly_v02')+f'/tile/7/{r}/{c}?sliceId=62'
def studygrid():
    for r in [48,49]:
        yield vessel_month(r,106)
        yield tile(getday('2025-03-27'),r,106)
    for x,y in [(115.68,-32.07),(103.74,1.25),(94.12,5.6),(94.12,5.37)]:
        for d in ('2020-03-07','2025-03-06'):yield tile(getday(d),*cell(x,y))
    for d in ['2025-03-16','2025-03-20','2025-03-22','2025-03-24']:yield tile(getday(d),49,106)
    for k,q in products():
        if 'presence' not in k and 'daily' in k:yield k+'_times',q['url']+'/slices?f=json'
def summary():
    for k in {**dict(probes()),**dict(studygrid())}:
        if not k.startswith(('ais','mar25')):continue
        r,c=map(int,k.split('_')[-2:])
        z,h=raw(a.get(k))
        i,j=np.where(z>0)
        d=pd.DataFrame(dict(x=-180+(256*c+j+.5)*.01,y=90-(256*r+i+.5)*.01,h=z[i,j]))
        if not len(d):print(k,'empty');continue
        print(k,len(i),round(np.nansum(z),2),np.round([d.x.min(),d.x.max(),d.y.min(),d.y.max()],3),'h max',d.iloc[d.h.argmax()].round(4).values)
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(studygrid()),'controls',sys.argv[2:])
    summary()
