"""Read binary marine logger files, UTC cross-check and content fingerprints."""
from archive import *
from datetime import datetime,timedelta
import pandas as pd, numpy as np, re
from collections import Counter
ZERO=datetime(2014,3,8)
def seconds(s,fmt):return (datetime.strptime(s,fmt)-ZERO).total_seconds()
def stamp(f):
    return seconds(f.split(' - ')[0],'%Y/%m/%d %H:%M:%S')+int(f.split(' - ')[1])/65536.
def utc(t):return (ZERO+timedelta(seconds=t)).strftime('%Y-%m-%dT%H:%M:%S.%f')[:-3]+'Z'
def split(b):
    head=b.split(b'\n',5)
    assert len(head)==6 and head[0].startswith(b'Record Header') and b'C0=1 C1=0' in head[3] and b'C2=0 C3=0' in head[4]
    rate,duration=map(int,re.search(rb'Rate (\d+) Duration (\d+)',head[2]).groups())
    d,foot=head[-1].rsplit(b'\nRecord Marker\n',1)
    assert b'data is ok' in foot and len(d)%2==0
    lines=foot.decode('ascii').splitlines()
    first,last=stamp(lines[0].split('-',1)[1]),stamp(lines[1].split('-',1)[1])
    return np.frombuffer(d,dtype='>u2'),rate,duration,first,last
def meta(z):
    file=next(n for n in z.namelist() if 'MetaData' in n and n.endswith('.txt'))
    m=z.read(file).decode('latin1').replace('\r','')
    ans={}
    for part in m.split('Curtin ID')[1:]:
        sn=int(part.strip().split()[0])
        def coord(k):
            a,b=re.search(k+r'.*?\s(\d+) deg +([0-9.]+)',part).groups()
            return int(a)+float(b)/60
        def pair(k):
            a,b=re.search(r'system clock set '+k+r'\s+([\w-]+ \d\d:\d\d:\d\d)\s+([0-9.-]+)',part).groups()
            return seconds(a,'%d-%b-%Y %H:%M:%S'),float(b)
        t1,d1=pair('1');t2,d2=pair('2')
        ans[sn]=dict(sn=sn,site=('Perth' if sn in (3315,3376) else ('Scott' if sn==3250 else 'Portland')),
             lat=-coord('Latitude'),lon=coord('Longitude'),t1=t1,t2=t2,d1=d1,d2=d2,
             offset=(d1*t2-d2*t1)/(t2-t1),ppm=1.e6*(d2-d1)/(t2-t1))
    return ans
def listed(z,sn):
    f=next(n for n in z.namelist() if str(sn) in n and ('IMOSFilesLocation' in n or 'rec_times' in n))
    result={}
    for line in z.read(f).decode('latin1').splitlines():
        if '.DAT' not in line:continue
        k,v=line.split(None,1)
        result[k]=seconds(v.strip(),'%d-%b-%Y %H:%M:%S' if 'rec_times' in f else '%Y-%m-%d %H:%M:%S.%f')
    return result
def verify():
    rows=[];sites=[]
    for z in archives():
        with z:
            filename=Path(z.filename).name
            assert checksum(Path(z.filename))==HASHES[filename]
            for sn,d in meta(z).items():
                sites.append(d)
                times=listed(z,sn)
                paths=[n for n in z.namelist() if f'/{sn}_' in n and n.endswith('.DAT')]
                assert len(times)==len(paths)
                for n in paths:
                    f=n.split('/')[-1]
                    ts=times[f]; b=z.read(n)
                    y,fs,dur,t,tb=split(b)
                    # The clock is faster by ppm * 1e-6. Solve t_log=t_utc+offset+rate*t_utc.
                    model=(t-d['offset'])/(1.+d['ppm']*1e-6)
                    dt=len(y)/fs
                    supplied=d['site']!='Portland'
                    start=ts if supplied else model
                    assert d['t1']<start<d['t2']
                    rows.append(dict(sn=sn,site=d['site'],archive=filename,path=n,sha256=hashlib.sha256(b).hexdigest(),
                        start=start,stop=start+dt,utc=utc(start),end=utc(start+dt),clock=t,listed=ts,linear=model,
                        clock_minus_list=t-ts,linear_minus_list=model-ts,source='UTC' if supplied else 'model',
                        rate=fs,nominal=dur,duration=dt,end_minus_samples=tb-t-dt,count=len(y),
                        min_count=y.min(),max_count=y.max(),avg=y.mean(),rms=y.std(),swapped_rms=y.byteswap().std()))
    a=pd.DataFrame(rows).sort_values(['sn','start']).reset_index(drop=True)
    q=pd.DataFrame(sites).sort_values('sn')
    assert len(a)==540 and a.path.is_unique and a.sha256.is_unique and len(q)==5
    a['seq']=a.groupby('sn').cumcount()
    a['gap_before']=a.start-a.groupby('sn').stop.shift()
    print(q[['sn','site','lat','lon','offset','ppm']].round(5).to_string(index=False))
    print(a.groupby(['sn','rate']).agg(n=('path','size'),duration=('duration','mean'),min_dt=('duration','min'),
        max_dt=('duration','max'),dcmin=('clock_minus_list','min'),dcmax=('clock_minus_list','max'),
        dlmin=('linear_minus_list','min'),dlmax=('linear_minus_list','max'),dtmin=('end_minus_samples','min'),
        dtmax=('end_minus_samples','max'),min_gap=('gap_before','min')).round(4).to_string())
    assert (a.rms<a.swapped_rms).all() and a.gap_before.min()>0
    assert (a[a.source=='UTC'].linear_minus_list.abs()<.1).all()
    assert (a[a.source=='model'].clock_minus_list.abs()<1.1).all()
    for name,data in [('records',a),('sites',q)]:data.to_csv(ROOT/f'{name}.csv',index=False,float_format='%.9f',lineterminator='\n')
def records():return pd.read_csv(ROOT/'records.csv')
def sites():return pd.read_csv(ROOT/'sites.csv').set_index('sn')
if __name__=='__main__':verify()
