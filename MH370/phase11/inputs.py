"""ATC-Caption-2025 v2 (15 Sep 2026). Attribution and report metadata in SOURCES.md."""
import hashlib, csv, zipfile, io
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd
from pyproj import Geod
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache'
CACHE.mkdir(exist_ok=True)
BASE='https://www.mh370-caption.net/wp-content/uploads/'
FILES={'atc.zip':('ATC-Caption-2025-v2.zip','17bae0234d59876b9c77b2088d2a6d8194b52384e93b51e90e3b3fbb83eaaed3'),
       'notice.pdf':('Note-ATC-Caption-2025-dataset.pdf','3389515525a568b00c410cbe8da9b266791736b7ac387434e8df6c7700daccf2'),
       'report.pdf':('ATC-Caption-2025-radar-data-report.pdf','a065686a6e8258cbd70269e32c4fe15a936de83b0709814b10f0479e835ca032'),
       'path.pdf':('MH370-KLumpur-MEKAR-realistic-trajectory-ATC-Caption-2025.pdf','10e6dc45b6b2cce85eaa444ddc3fc721a408ac1d6c83cafc9627ac0edad87e0a')}
G=Geod(ellps='WGS84')
def get(key):
    file=CACHE/key
    url,sha=FILES[key]
    if not file.is_file():
        import requests
        with requests.get(BASE+url,timeout=155) as r:
            r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==sha
            file.write_bytes(r.content)
    assert hashlib.sha256(file.read_bytes()).hexdigest()==sha,(key,'check for changed version')
    return file
@lru_cache(1)
def index():
    z=zipfile.ZipFile(get('atc.zip'))
    names={f.split('/',1)[1]:f for f in z.namelist() if not f.startswith('__') and not f.endswith('/')}
    return z,names
def files():
    z,paths=index()
    return {f.split('/')[-1][:-4]:f for f in paths if (f.startswith(('Traffic CSV/','MH370 CSV/')) or '/' not in f) and f.endswith('.csv')}
def raw(name):
    z,paths=index()
    rows=list(csv.reader(io.StringIO(z.read(paths[files()[name]]).decode('utf-8-sig'))))
    return rows[0],rows[1:]
@lru_cache(40)
def read(name):
    header,lines=raw(name)
    # Only parse these leading numeric columns. Some later fields have unescaped separators.
    n=16 if name=='MH370_ModeS_wind' else (9 if 'ADS' in name else 13)
    assert min(map(len,lines))>=n
    df=pd.DataFrame([row[:n] for row in lines],columns=header[:n])
    df=df.apply(pd.to_numeric,errors='raise').astype(float)
    assert np.isfinite(df.ToD).all() and df.ToD.between(0,86400).all()
    return df
def save(df,name,fmt='%.9f'):
    df.to_csv(ROOT/(name+'.csv'),index=False,float_format=fmt)
def inventory():
    for key in FILES:get(key)
    z,names=index()
    assert len(z.namelist())==806 and not z.testzip()
    res=[]
    for k in sorted(files()):
        header,lines=raw(k)
        a=read(k)
        x=a.ToD
        one=a.drop_duplicates()
        res.append(dict(source=k,reports=len(x),unique=len(one),times=x.nunique(),same_time_other=len(one)-x.nunique(),
           begin=x.min(),end=x.max(),max_gap=np.diff(np.unique(x)).max(),columns=len(header),
           other_columns=sum(len(line)!=len(header) for line in lines),
           missing_position=a[['lon','lat']].isna().any(axis=1).sum() if 'lon' in a else None))
    d=pd.DataFrame(res)
    assert len(d)==30
    save(d,'inventory')
    print(len(d),d.reports.sum(),d.other_columns.sum(),len([p for p in names if p.startswith('Merging/') and p.endswith('.csv')]))
    for kind in ['SSR','PSR']:
        a,b=[read('BW_'+kind+'_MH370'+v) for v in ('','_corrected')]
        altered=[k for k in a if not np.allclose(a[k],b[k],rtol=0,atol=1.e-8,equal_nan=True)]
        assert altered==['theta','lat','lon'],altered
        print(kind,len(a),a.ToD.nunique(),a.drop_duplicates().shape[0])
if __name__=='__main__':inventory()
