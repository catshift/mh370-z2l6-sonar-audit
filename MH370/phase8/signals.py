"""Read numerical observations from the Malaysian 47-page log and the later two preflight rows."""
from pathlib import Path
from datetime import datetime
import re,hashlib,json,requests
import pandas as pd,numpy as np
import pymupdf as fitz
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
DOCS={
'sir':('https://www.mot.gov.my/my/Laporan%20Siasatan%20Mh370/01-Laporan/MH370SafetyInvestigationReport.pdf','b39fa554b38c8e156fbb0f09567de0baf32bafaf012b0f2b80133745f3ed1f32'),
'boeing':('https://www.mot.gov.my/my/Laporan%20Siasatan%20Mh370/02-Appendices/Appendices%20Set%201%20-%207%20Appendices%201.1A%20to1.9A/Appendix-1.6E-Aircraft-Performance-Analysis-MH370-%289M-MRO%29.pdf','451226f436f3e99bd72d1bc0d31b381167d39fb0888da49f9bc62a762945e69e'),
'mot':('https://www.mot.gov.my/en/Laporan%20MH%20370/MH370%20Data%20Communication%20Logs.pdf',
       'f6450fa13ae0da776f5fa7ba225acd7daf6f311f136f0f7207c3d4efe4fb8f9b'),
'springer':('https://link.springer.com/content/pdf/10.1007/978-981-10-0379-0.pdf','37554ca5f0c0ef14fddb825748d9f9dc9059a26563f783a3e4dfafcd0ced91b2'),
'holland':('https://arxiv.org/pdf/1702.02432','c76dd9f1b6c341e99d95c68002202aad7ba6797eb1f1b343f00468235cd22821')}
EPOCH=datetime(2014,3,7,18)
def fetch(key):
    url,digest=DOCS[key]
    p=CACHE/(key+'.pdf')
    if not p.exists():
        r=requests.get(url,timeout=120);r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==digest
        p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    return p
def packets():
    data=[]
    def add(pg,utc,k,bf,bt=None,segment=''):
        ts=datetime.strptime(utc,'%d/%m/%Y %H:%M:%S.%f')
        data.append(dict(page=pg,utc=ts.isoformat(timespec='milliseconds'),seconds=(ts-EPOCH).total_seconds(),
                         channel=k,bfo=int(bf),bto=int(bt) if bt is not None else np.nan,kind=segment))
    # ATSB update to SU logs, December 2014. Page 0 denotes these two manually transcribed rows.
    add(0,'7/03/2014 15:59:55.413','R600',99,19380)
    add(0,'7/03/2014 15:59:56.413','R600',99,19380)
    with fitz.open(fetch('mot')) as d:
        assert len(d)==47
        for page in range(3,48):
            s=d[page-1].get_text()
            bits=re.split(r'(?=\d/03/2014 \d\d:\d\d:\d\d\.\d{3})',s)[1:]
            assert s.count('Channel RX')==sum('Channel RX' in z for z in bits)
            for a in bits:
                if 'Channel RX' not in a:continue
                key=a.splitlines()[1].split('-')[1]
                if 'C-Channel RX' in a:key='C'
                v=re.findall(r'^(-?\d+)$',a.split('Channel RX')[-1],re.M)
                assert len(v)==(1 if key=='C' else 2),(page,key,a[:200])
                kind=''
                if key=='C':
                    code=a.splitlines()[6]
                    kind=next(t for t in ('Test','Status Report','Channel Release','Telephony Acknowledge') if t in code)
                add(page,a.splitlines()[0],key,*v,segment=kind)
    f=pd.DataFrame(data).sort_values('seconds',kind='stable').reset_index(drop=True)
    f['bto_4600']=np.where(f.channel=='R600',f.bto-4600,np.where(f.channel=='R1200',f.bto,np.nan))
    corrections={51700:5,49660:4}
    f['n_anomaly']=f.bto.map(corrections).fillna(0).astype(int)
    f['bto_7820']=f.bto_4600-f.n_anomaly*7820
    f['bto_7812p5']=f.bto_4600-f.n_anomaly*7812.5
    f['repeated']=f.duplicated(['utc','channel','bfo','bto'])
    assert len(f)==599 and f.n_anomaly.sum()==9
    return f
def describe(f):
    a=f[f.channel=='C'].copy()
    a['call']=np.where(a.seconds<10000,1,2)
    out=[]
    for i,b in a.groupby('call'):
        assert len(b)==[51,29][i-1]
        for tag,c in [('all',b),('initial',b[b.seconds<b.seconds.min()+10]),('late',b[b.seconds>=b.seconds.min()+10])]+list(b.groupby('kind')):
            x=c.seconds.to_numpy();z=c.bfo.to_numpy()
            out.append(dict(call=i,segment=tag,n=len(c),distinct=c.utc.nunique(),first=c.utc.min(),last=c.utc.max(),
                            mean_hz=z.mean(),sd_hz=z.std(ddof=1),low=z.min(),high=z.max(),t_mean=x.mean(),
                            slope_hz_sec=np.polyfit(x-x.mean(),z,1)[0] if np.ptp(x)>0 else np.nan))
    return pd.DataFrame(out)
def main():
    for key in DOCS:fetch(key)
    f=packets();q=describe(f)
    f.to_csv(ROOT/'observations.csv',index=False,float_format='%.4f')
    q.to_csv(ROOT/'calls.csv',index=False,float_format='%.7f')
    print(f.groupby('channel').size().to_dict());print(q.round(3).to_string(index=False))
    print(f[(f.channel!='C')&(f.seconds>0)][['page','utc','channel','bfo','bto','bto_7820','bto_7812p5']].to_string(index=False))
if __name__=='__main__':main()
