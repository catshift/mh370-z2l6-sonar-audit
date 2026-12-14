"""Four-station windows about each public hypocentre with M >=4.5. Save hashes only in version control."""
from catalog96 import *
from concurrent.futures import ThreadPoolExecutor
def plan():
    a=pd.read_csv(P96/'events.csv')
    u=a.query('mag>=4.5')
    rows=[]
    for b in u.itertuples():
        t=pd.Timestamp(b.utc)
        lo=t.floor('s')-pd.Timedelta(seconds=1200)
        hi=lo+pd.Timedelta(seconds=8400)
        for j,(net,s,loc,x,y,fs) in enumerate(ST):
            params=dict(net=net,sta=s,loc=loc,cha='BHZ',starttime=lo.strftime('%Y-%m-%dT%H:%M:%S'),endtime=hi.strftime('%Y-%m-%dT%H:%M:%S'))
            url=requests.Request('GET',BASE+'dataselect/1/query',params=params).prepare().url
            rows.append(dict(id=b.id,day=b.id,station=s,net=net,loc=loc,fs=fs,begin=lo.isoformat(),origin=(t-lo).total_seconds(),
                   file=b.id+'_'+s+'.mseed',url=url))
    return rows
def get(r,folder=C96):
    path=folder/r['file']
    for i in range(3):
        try:
            if not path.exists():
                response=requests.get(r['url'],timeout=(10,60))
                if response.status_code==204:
                    return dict(**r,status=204,bytes=0,sha256='')
                response.raise_for_status()
                b=response.content
                # Preserve partial records for an explicit gap audit in the decoder.
                assert 512<=len(b)<5000000 and b[:6].isdigit() and b[6:7] in b'DRQM',(len(b),b[:65])
                path.write_bytes(b)
            b=path.read_bytes()
            return dict(**r,status=200,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        except Exception as e:
            if i==2:print(r['file'],str(e)[:96],flush=True);return dict(**r,status=0,bytes=0,sha256='')
            time.sleep(i+1)
def main():
    rows=[]
    with ThreadPoolExecutor(2) as pool:
        for r in pool.map(get,plan()):
            rows.append(r)
            if len(rows)%4==0:
                print(r['id'],len(rows),[v['status'] for v in rows[-4:]],flush=True)
                pd.DataFrame(rows).to_csv(P96/'waveforms.csv',index=False)
    assert all(u['status'] for u in rows)
if __name__=='__main__':main()
