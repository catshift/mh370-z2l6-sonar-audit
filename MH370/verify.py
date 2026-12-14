"""Read-only, offline acceptance checks on the submitted research files. Python 3.10+, stdlib."""
import csv,json,gzip,sys,re,math,io,hashlib
from pathlib import Path
from urllib.parse import unquote
from datetime import datetime
ROOT=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Run without -O to retain assertions')
def rows(name):
    p=ROOT/name
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)
def get(name,**fields):
    return [r for r in rows(name) if all(r[k]==str(v) for k,v in fields.items())]
def one(name,**fields):
    r=get(name,**fields)
    assert len(r)==1,(name,fields,len(r))
    return r[0]
def close(a,b,tol=1e-5):assert abs(float(a)-b)<=tol,(a,b,tol)
def docs():
    dirs=[ROOT,ROOT/'atlas']+[ROOT/('phase'+str(i)) for i in range(2,18)]
    bad=[];n=0
    for d in dirs:
        for p in d.glob('*.md'):
            s=p.read_text(encoding='utf8')
            for ref in re.findall(r'\]\(([^)]*)\)',s):
                name=unquote(ref.split('#')[0])
                if not name or name.startswith(('http://','https://','mailto:')):continue
                n+=1
                if not (p.parent/name).exists():bad.append([str(p),ref])
    assert not bad,bad
    print('Local document references:',n)
def checks():
    d=list(rows('phase8/observations.csv'))
    v,u=d[-2:]
    close((datetime.fromisoformat(u['utc'])-datetime.fromisoformat(v['utc'])).total_seconds(),8.027)
    assert [float(r['bfo']) for r in d[-3:]]==[252,182,-2]
    assert [float(r['bto_7820']) for r in d[-3:]]==[18040,18400,18380]
    close(u['bto_7812p5'],18410.)
    print('SATCOM offsets and interval OK')
    a=one('phase10/bands.csv',phase=0,w=15,ft=-1)
    close(float(a['blank'])/float(a['area'])*100,.00909257)
    b=one('phase10/unions.csv',sector='mid')
    close(b['outside2'],8.912952)
    r=list(rows('phase10/verified25.csv'))
    assert {q['full_id'] for q in r if float(q['native_clear_m'])>=100}=={'B0025','B0086','B0106'}
    assert len(list(rows('phase6/review26.csv')))==26
    print('Published mosaic-area and component checks OK')
    r=list(rows('phase16/records.csv'))
    assert len(r)==540 and len({q['sn'] for q in r})==5
    hrs=sum(int(q['count'])/int(q['rate']) for q in r)/3600
    close(hrs,46.05,.01)
    assert len(get('phase14/published.csv',source='Table1'))==19
    print('Civil recordings:',len(r),'records, %.3f instrument h'%hrs)
    d=list(rows('phase17/points.csv'))
    assert len(d)==124 and len({p['id'] for p in d})==124
    assert len(get('phase17/bridge_direct.csv.gz',group='any'))==124
    assert sum(int(q['passed1'])>0 for q in get('phase17/bridge_direct.csv.gz',group='any'))==71
    q=get('phase17/bridge_finebend.csv.gz',group='south11')
    assert [sum(float(r['smallest1'])<=k for r in q) for k in (0,60,90)]==[10,13,17]
    data=(ROOT/'atlas/data.js').read_text(encoding='utf8')
    a=json.loads(data.strip().removeprefix('const study = ').removesuffix(';'))
    assert len(a['points'])==66 and len(a['tiles'])==57 and len(a['slower'])==1185 and len(a['faster'])==784
    for key in a['tiles']:
        assert (ROOT/'atlas/snips'/(key+'.png')).read_bytes()[:8]==b'\x89PNG\r\n\x1a\n'
    c={}
    for r in get('phase17/nearest.csv.gz',hold='last',km=0,cap=10,end=1):c[r['id'],r['subset']]=float(r['dist'])
    for p in a['points']:
        for k,s in [('near','broad'),('six','six'),('fast','fast')]:close(p[k],c[p['id'],s],.00051)
    assert sum(c[k,'broad']<=1 for k in a['tiles'])==42
    print('Atlas: 66 locations, 57 tiles and 198 distances checked')
    a=one('phase17/cross.csv',subset='all',stamp=0)
    assert [int(a[k]) for k in ('n','fits','empty','residual','stable')]==[822300,5187,85564,2834,1185]
    q=list(rows('phase17/disk.csv.gz'))
    assert len(q)==1185 and all(r['rule']=='2' and r['fl']=='390.0000000' and r['err'] in ('1','4') for r in q)
    assert sum(r['disk_check']=='True' for r in q)==970
    assert all(int(r['stable'])==0 for r in get('phase17/cross.csv',subset='fast'))
    x=one('phase17/translation.csv',direction='along',km=-100)
    assert int(x['inside'])==769
    d=get('phase17/extended/arrivals.csv.gz',dataset='full',cap=10,limit=1)
    assert len(d)==171 and sum(int(x['hits']) for x in d)==0
    m=get('phase17/extended/terrain.csv.gz',sn=3275,tag='k4034_30328')
    assert len(m)==2451 and min(float(x['land_km']) for x in m)>358
    v=list(rows('phase17/extended/diverted_controls.csv'))
    assert len(v)==92
    assert sum(float(x['weak'])>=float(v[0]['weak']) for x in v[1:])==11
    print('Terminal overlap, acoustic timing and controls OK')
if __name__=='__main__':
    checks()
    if '--tables' not in sys.argv:docs()
    print('PASS')
