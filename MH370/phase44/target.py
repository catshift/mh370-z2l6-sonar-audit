"""Small date/site requests for analysis, raw images stay local. Global Fishing Watch CC BY-NC 4.0."""
from available import *
def getday(day):
    k=pd.read_csv(HERE/'vessel_presence_hours_daily_v02.csv')
    return k[k.date==str(pd.Timestamp(day).date())].sliceId.item()
def key(sid,r,c):return f'ais_{sid}_{r}_{c}'
def cell(x,y):return int((90-y)//2.56),int((x+180)//2.56)
def tile(sid,r,c):return key(sid,r,c),url()+f'/tile/7/{r}/{c}?sliceId={sid}'
def probes():
    for d in ['2025-03-15','2025-03-25','2025-03-26']:
        for r in (48,49):yield tile(getday(d),r,106)
    for d in ['2020-03-07','2020-03-08']:yield tile(getday(d),*cell(94.129,5.366))
if __name__=='__main__':a.harvest(dict(probes()),'probes',sys.argv[1:])
