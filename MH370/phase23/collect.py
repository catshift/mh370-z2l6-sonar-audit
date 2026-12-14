"""Read public 2025 CAPTION archives. No third-party code, file extraction or macro execution."""
from pathlib import Path
import sys
import hashlib,zipfile,requests
import pandas as pd
D=Path(__file__).resolve().parent
CACHE=D/'.cache'
CACHE.mkdir(exist_ok=True)
CBASE='https://www.mh370-caption.net/wp-content/uploads/'
URLS=dict(traffic=CBASE+'Caption-SIOtraffic.zip',report=CBASE+'Caption-analysis-MH370-flights-after-FMT.pdf',
  atc=CBASE+'ATC-Caption-2025-radar-data-report.pdf')
def pull(k):
    link=URLS[k]
    f=CACHE/link.split('/')[-1]
    if not f.exists():
        try:
            with requests.get(link,timeout=(15,100),stream=True) as res:
                res.raise_for_status()
                n=int(res.headers.get('content-length','0'))
                print(k,res.headers.get('content-type'),n,flush=True)
                if n>400_000_000:raise ValueError(n)
                tmp=f.with_suffix('.part')
                with tmp.open('wb') as dst:
                    for v in res.iter_content(262144):
                        dst.write(v)
                        if dst.tell()>400_000_000:raise ValueError('large download')
                with tmp.open('rb') as check:
                    assert check.read(2)==(b'PK' if f.suffix=='.zip' else b'%P')
                tmp.replace(f)
        except Exception as ex:
            print('failed',k,type(ex).__name__,str(ex)[:160])
            return
    if f.suffix=='.zip':
        with zipfile.ZipFile(f) as z:
            df=pd.DataFrame([dict(name=a.filename,bytes=a.file_size,time='-'.join(map(str,a.date_time)),
                    compressed=a.compress_size,crc=a.CRC) for a in z.infolist()])
            df.to_csv(D/(k+'_list.csv'),index=False)
            print(len(df),'items',df.bytes.sum(),'bytes',df.name.head(5).tolist())
    with f.open('rb') as data:
        return dict(id=k,url=link,bytes=f.stat().st_size,sha256=hashlib.file_digest(data,'sha256').hexdigest())
if __name__=='__main__':
    rows=[pull(k) for k in (sys.argv[1:] or URLS)]
    if len(sys.argv)==1:pd.DataFrame([r for r in rows if r]).to_csv(D/'sources.csv',index=False)
