"""Retrieve only public BHZ windows. No accounts, credentials or submitted messages."""
from pathlib import Path
import sys,hashlib,time,requests
import pandas as pd
P=Path(__file__).resolve().parent
C=P/'.cache';C.mkdir(exist_ok=True)
ST=[('II','COCO','10',96.8349,-12.1901,40),('II','DGAR','10',72.4525,-7.4121,40),
    ('G','AIS','00',77.5692,-37.7964,20),('IU','NWAO','10',117.239,-32.9277,40)]
DAYS=['0308','0118','0125','0202','0209','0216','0223','0301','0304','0315','0322','0329','0405']
BASE='https://service.earthscope.org/fdsnws/'
def fetch(day,st,metadata=False):
    net,sta,loc,x,y,fs=st
    date='2014-'+day[:2]+'-'+day[2:]
    args=dict(net=net,sta=sta,loc=loc,cha='BHZ',starttime=date+'T00:00:00',endtime=date+'T02:20:00')
    if metadata:args.update(level='channel',format='text')
    name=f'{sta}_{day}.'+('txt' if metadata else 'mseed')
    u=BASE+('station' if metadata else 'dataselect')+'/1/query'
    url=requests.Request('GET',u,params=args).prepare().url
    path=C/name
    for it in range(3):
        try:
            if not path.exists():
                r=requests.get(url,timeout=(12,50))
                r.raise_for_status()
                b=r.content
                if metadata:assert b.startswith(b'#') and b'BHZ' in b,b[:80]
                else:assert 30000<len(b)<5000000 and b[:6].isdigit() and b[6:7] in b'DRQM',(len(b),b[:65])
                path.write_bytes(b)
            b=path.read_bytes()
            return dict(day=day,station=sta,net=net,loc=loc,x=x,y=y,fs=fs,file=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=url)
        except Exception as e:
            if it==2:print(day,sta,str(e)[:205],flush=True);return
            time.sleep(1+it)
def run(mode):
    meta=mode=='metadata'
    days=DAYS if mode=='all' else DAYS[:1]
    rows=[]
    for day in days:
        for st in ST:
            r=fetch(day,st,meta)
            if r is not None:rows.append(r)
        print(day,len(rows),[x['bytes'] for x in rows[-4:]],flush=True)
    if rows:pd.DataFrame(rows).to_csv(P/(mode+'.csv'),index=False)
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'event')
