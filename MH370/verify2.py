"""Read-only validation of saved evidence, Python >=3.10 stdlib. No credentials or network."""
from verify import ROOT,rows,one,get,close
from collections import Counter,defaultdict
from statistics import median
from urllib.parse import unquote
import base64,hashlib,math,json,re,struct,sys,zlib
if not __debug__:raise SystemExit('Please run with assertions on')
def total(q,key):return math.fsum(float(x[key]) for x in q)
def mdlinks():
    bad=[];count=0
    for d in [ROOT,ROOT/'line',ROOT/'atlas']+[ROOT/f'phase{i}' for i in range(2,109)]:
        for p in d.glob('*.md'):
            for raw in re.findall(r'\]\(([^)]*)\)',p.read_text(encoding='utf-8-sig')):
                k=unquote(raw.split('#',1)[0])
                if not k or k.startswith(('http://','https://','mailto:')):continue
                count+=1;q=(p.parent/k).resolve()
                if not q.exists() or ROOT not in (q,*q.parents):bad.append((p.name,k))
    assert not bad,bad
    print('Relative Markdown links:',count)
def integrity():
    m=ROOT/'STAGE2.sha256'
    if not m.exists():raise FileNotFoundError(m)
    paths=set()
    for line in m.read_text(encoding='utf8').splitlines():
        digest,name=line.split('  ',1)
        assert name not in paths and ROOT in (ROOT/name).resolve().parents
        paths.add(name)
        h=hashlib.sha256()
        with (ROOT/name).open('rb') as f:
            for b in iter(lambda:f.read(1048576),b''):h.update(b)
        assert h.hexdigest()==digest,('SHA256',name)
    assert len(paths)>1300
    # Check that the index covers every second-stage report and that each
    # recipe names an actual versioned entry point.
    index=(ROOT/'STAGE2.md').read_text(encoding='utf8')
    reports={p for p in paths if p.endswith('/REPORT.md')}
    assert len(reports)==50 and all(p in index for p in reports)
    guide=(ROOT/'REPRODUCE2.md').read_text(encoding='utf8')
    folders=set();count=0
    for folder,steps in re.findall(r'^\|\[(phase\d+|line)\]\(.*?\)\|(.+)\|$',guide,re.M):
        folders.add(folder)
        for s in re.findall(r'`(\w+\.py)\b[^`]*`',steps):
            assert folder+'/'+s in paths,(folder,s)
            count+=1
    assert folders=={'phase'+str(i) for i in range(18,109)}|{'line'} and count>=375
    for link in re.findall(r'(?:src|href)="([^"]+)"',(ROOT/'line/index.html').read_text(encoding='utf8')):
        if not link.startswith(('https://','#')):assert (ROOT/'line'/link).is_file(),link
    print('Reports indexed:',len(reports),'script entries:',count)
    print('SHA-256 checked:',len(paths))
def evidence():
    r=list(rows('phase26/nights.csv'))
    assert len(r)==596 and len({x['delta'] for x in r})==596
    a={x['delta'] for x in rows('phase26/failures.csv')}
    assert len(a)==5 and {x['delta'] for x in r if not x['take']}==a
    assert sum(t['usable']=='True' for t in r)==286
    t=one('phase26/tests.csv',radius=1,criterion='strong',compare='other',view='all',omit=0)
    assert tuple(int(t[k]) for k in ['hits','n','other_hits','other_n'])==(6,45,11,241)
    assert len(list(rows('phase30/pair.csv')))==2
    p=get('phase87/peaks.csv',day=66)
    spot=min(p,key=lambda a:abs(float(a['lat'])-5.36855)+abs(float(a['lon'])-94.12915))
    close(spot['snr'],9.97415)
    assert float(spot['f_wing'])<.12 and len(p)==19
    close(next(rows('phase87/targetA.csv'))['snr'],11.46965)
    assert len(list(rows('phase87/same.csv')))==9
    registry=list(rows('phase32/registry.csv'))
    assert len(registry)==669
    h=list(rows('phase85/reports.csv'))
    assert len(h)==45 and all(t['file'] in {x['file'] for x in registry} for t in h)
    z=get('phase59/phase.csv.gz',group='Q01',shift=0,obj=2,h=125,heading='53.77706752')
    assert len(z)==2 and all(q['n']=='4208' and q['overlap']=='0' for q in z)
    y=list(rows('phase72/replayed.csv'))
    assert len(y)==7 and all(r['equal']=='True' for r in y)
    a=get('phase73/partition.csv',phase=0,rule=4,group='holiday')
    assert len(a)==7
    for k,j in zip(['km2','open','inner','image'],[570.101326,481.159271,14.658620,74.283435]):close(total(a,k),j)
    close(sum(total(a,k) for k in ['open','inner','image']),total(a,'km2'))
    assert all(x['match']=='True' for x in rows('phase74/checks.csv'))
    print('Night-light, catalogue, terrain and map reproductions OK')
def flight():
    for name,r in [('base',85.669),('double',98.9886),('less',96.6334)]:
        t=one('phase88/belt.csv',case=name,nm=25,turn=60);close(t['percent'],r,.0001)
        close(float(t['area'])/float(t['region'])*100,r,.0001)
    t=one('phase89/tests.csv',condition='all',site='all')
    assert t['cases']=='42' and t['panels']=='13' and t['panels_matched']=='103'
    a=[q for q in get('phase89/translations.csv',condition='all',site='all') if int(q['move'])!=0]
    assert len(a)==120 and sum(int(x['panels'])>=13 for x in a)==103
    for name,n,v in [('all',45,21.37727),('straight',13,6.21525)]:
        k=one('phase92/separation.csv',group=name);assert int(k['n'])==n;close(k['apart'],v,.0002)
    for kind,n,v in [('original',504,79.2820),('arc93',561,12.6495)]:
        a=[q for q in rows('phase94/injection.csv') if q['kind']=='all' and q['src']==q['dest']=='GA' and q['model']==kind and float(q['S'])==6]
        assert len(a)==1 and int(a[0]['n'])==576 and int(a[0]['count'])==n
        close(a[0]['med_km'],v,.0001)
    assert len({q['id'] for q in rows('phase96/levels.csv')})==13
    k=one('phase97/tests.csv',mode='primary',rank='third',sample='new')
    assert (k['count'],k['ge'])==('25','10');close(k['event'],5.675,.0005)
    print('Flight envelope, translation test, terminal branches and island detections OK')
def features(p):
    j=json.loads((ROOT/p).read_text(encoding='utf8'))
    assert j['type']=='FeatureCollection'
    return j['features']
def png(g):
    # Decode PNG filters directly. Check raw grayscale bytes even without a web browser.
    d=base64.b64decode(g['png'],validate=True)
    assert d[:8]==b'\x89PNG\r\n\x1a\n'
    a=8;payload=bytearray()
    while a<len(d):
        n=struct.unpack_from('>I',d,a)[0];typ=d[a+4:a+8];data=d[a+8:a+8+n]
        assert zlib.crc32(typ+data)==struct.unpack_from('>I',d,a+8+n)[0]
        if typ==b'IHDR':
            w,h,*mode=struct.unpack('>IIBBBBB',data);assert mode==[8,0,0,0,0] and (w,h)==(g['w'],g['h'])
        if typ==b'IDAT':payload.extend(data)
        a+=n+12
    b=zlib.decompress(payload);assert len(b)==(w+1)*h
    raw=bytearray();last=bytearray(w)
    for j in range(h):
        k=j*(w+1);t=b[k];u=bytearray(b[k+1:k+w+1]);assert t<=4
        if t:
            for i in range(w):
                left=u[i-1] if i else 0;top=last[i];corner=last[i-1] if i else 0
                if t==1:v=left
                elif t==2:v=top
                elif t==3:v=(left+top)//2
                else:
                    x,y,z=abs(top-corner),abs(left-corner),abs(left+top-2*corner)
                    v=left if x<=min(y,z) else (top if y<=z else corner)
                u[i]=(u[i]+v)&255
        raw.extend(u);last=u
    assert hashlib.sha256(raw).hexdigest()==g['sha256']
    return raw
def scan(paths):
    # Pixel-boundary segments are integer, horizontal or vertical, with even/odd filling.
    out=set()
    for part in paths:
        rows0=defaultdict(list)
        for ring in part:
            assert ring[0]==ring[-1]
            for (x,y),(i,j) in zip(ring,ring[1:]):
                assert x==i or y==j
                for v in range(min(y,j),max(y,j)):rows0[v].append(x)
        for v,line in rows0.items():
            line.sort();assert len(line)%2==0
            for l,r in zip(line[::2],line[1::2]):out.update((u,v) for u in range(l,r))
    return out
def points(g,f):
    def vertex(x,y):
        i=(x-g['x0'])/g['dx'];j=(y-g['y0'])/g['dy']
        close(i,round(i));close(j,round(j))
        return round(i),round(j)
    t=f['geometry'];p=t['coordinates']
    return scan([[[vertex(*v) for v in ring] for ring in part] for part in (p if t['type']=='MultiPolygon' else [p])])
def viewer():
    canvas=(ROOT/'line/data.js').read_text(encoding='utf8').strip()
    d=json.loads(canvas.removeprefix('const lineData=').removesuffix(';'))
    assert len(d)==6
    big,small=[{u['properties']['id']:u for u in features(name)} for name in ['phase82/panels.geojson','phase100/within600.geojson']]
    assert len(big)==30 and len(small)==26
    seen=set();full=0;cut=0
    for g in d:
        raw=png(g);w=g['w']
        for t in g['features']:
            i=t['id'];assert i not in seen;seen.add(i)
            p=points(g,big[i]);assert len(p)==t['n'] and p==scan(t['paths'])
            assert all(raw[b*w+a]==243 for a,b in p)
            assert all(raw[b*w+a-4:b*w+a+5]==b'\xf3'*9 for a,y in p for b in range(y-4,y+5))
            full+=len(p)
            if t['unit']:
                q=points(g,small[i])
                assert q<=p and len(q)==t['unit']['n'] and q==scan(t['unit']['paths'])
                cut+=len(q)
            else:assert i not in small
    assert (full,cut)==(119486,57446) and seen==set(big)
    print('Viewer: six PNGs, 30 full and 26 clipped polygons. Verified centres:',full,cut)
def line():
    d=list(rows('phase82/index.csv'))
    b=list(rows('line/pairs.csv'));loc=features('line/pairs.geojson')
    assert len(b)==len(loc)==15 and sum(r['line_basis']=='map' for r in b)==7
    for r,g in zip(b,loc):
        assert r['pair']==str(g['id']) and r=={k:str(v) for k,v in g['properties'].items()}
        assert g['geometry']['coordinates']==[float(r['mid_lon']),float(r['mid_lat'])]
        for side in ['NW','SE']:
            u=one('phase82/index.csv',id=r[side])
            assert u['pair']==r['pair'] and u['block']==r['block'] and u['pixels']==r[side+'_cells']
            assert r[side+'_cells600']==one('phase100/cases.csv',case='axis',id=r[side])['pixels']
    assert len(d)==30 and len({r['pair'] for r in d})==15 and total(d,'pixels')==119486
    close(total(d,'km2'),2.997295)
    a=[abs(float(t['L6_m'])) for t in rows('phase85/distances.csv') if t['L6_m']]
    assert len(a)==7 and max(a)<12.8
    m=next(rows('phase86/shift.csv'))
    assert int(m['n'])==14399 and float(m['best'])<float(m['observed']) and int(m['reached'])==0
    h=get('phase99/parts.csv',keep='True');assert len(h)==87 and sum(t['both']=='True' for t in h)==75
    a=get('phase100/cases.csv',case='axis');assert total(a,'pixels')==57446
    close(total(a,'km2'),1.4421,.0001)
    assert max(a,key=lambda t:float(t['radius_m']))['id']=='Go-0008'
    v=get('phase101/ledger.csv',code=243)
    assert total(v,'n')==190876 and total(v,'n')-119486==total(list(rows('phase102/rest.csv')),'pixels')
    assert total([r['properties'] for r in features('phase102/rest.geojson')],'pixels')==71390
    z,u=[one('phase101/largest.csv',block=2,conn=8,code=key,opening=k) for key,k in [('zero',0),('union',9)]]
    assert u['r']==z['r'];close(u['area'],2.18944);close(z['area'],1.48763)
    x=[t['properties'] for t in features('phase101/b0006.geojson')]
    close(total(x,'km2'),float(u['area']));assert total(x,'n')==87410
    a=list(rows('phase102/checks.csv'));assert len(a)==27 and max(abs(float(x['delta'])) for x in a)<.0001
    print('Line assignment and native-pixel inventory OK')
def ranking():
    m=one('phase103/draws.csv',draws=100000000)
    assert float(m['prior_max'])<7.e-11 and float(m['prior_tv'])<1.2e-8
    q=list(rows('phase103/rank.csv'));assert len(q)==20
    close(total(q[:10],'prob'),float(m['top10']),1.e-7)
    assert len({(r['i'],r['j']) for r in q})==20
    close(m['prob_det'],.759743936);close(m['win_p'],.018207532)
    close(m['after_b'],.25*(1-float(m['det_b']))/(1-float(m['prob_det'])))
    assert len([r for r in rows('phase103/origins.csv') if float(r['center_d'])<0])==4
    raw=list(rows('phase104/aligned.csv.gz'))
    assert len(raw)==len({r['source_row'] for r in raw})==5729
    assert [u['source_row'] for u in raw if float(u['original_m'])>.001]==['11433']
    assert Counter(x['kind'] for x in raw)=={'a':2822,'b':2907}
    assert all(len({x['parent0'] for x in raw if x['kind']==k})==19 for k in 'ab')
    assert one('phase104/omit.csv',root='b-35624')['sq01_rank']=='118'
    close(one('phase104/ancestry.csv',rank=1)['founder_b'],.879409)
    for goal,distinct,rank,km,pooled in [(240,30,247,126.5333,42),(252,28,326,484.3969,143)]:
        v=get('phase104/seeds.csv',goal=goal)
        assert len(v)==33 and {int(r['offset']) for r in v}==set(range(33))
        b=[r for r in v if int(r['offset'])>0]
        a=[int(r['sq01_rank']) for r in b]
        assert len({(r['win_i'],r['win_j']) for r in b})==distinct
        assert min(a)>1 and sum(r<=10 for r in a)==1 and median(a)==rank
        assert median(int(r['orig10_kept']) for r in b)==0
        close(median(float(r['shift_km']) for r in b),km,.0001)
        assert int(one('phase104/pooled.csv',case='pooled_'+str(goal))['sq01_rank'])==pooled
    assert one('phase104/seeds.csv',goal=252,offset=0)['sq01_rank']=='478'
    assert one('phase105/averages.csv',case='turn')['sq01_rank']=='1'
    z=list(rows('phase105/states.csv.gz'))
    assert [(x['kind'],x['source_row']) for x in z]==[(x['kind'],x['source_row']) for x in raw]
    u=[float(r['glide37']) for r in z if r['kind']=='a']
    assert len(u)==2822 and 203<min(u)<204 and 223<max(u)<224
    v=one('phase105/limits.csv',rank=1,S=300,threshold=2.5)
    close(v['weight'],.879569);assert float(v['relaxed'])<1.e-12
    print('100M replay, 38 ancestors, 64 refits and two terminal classes OK')
def geography():
    r=one('phase106/replication.csv',layer='pod_total_ind')
    assert r['n']=='47300' and float(r['maximum'])<5.e-8
    q=get('phase106/omitted.csv.gz',pod=0)
    assert len(q)==1276 and len({(r['i'],r['j']) for r in q})==len(q)
    a=next(rows('phase106/area25.csv'))
    close(total(q,'visible'),float(a['visible_nopod']),.001)
    close(total([t for t in q if abs(float(t['d']))<=25],'visible'),4239.189,.01)
    b=[t for t in q if float(t['cover'])>.5]
    assert len(b)==1092 and all(float(t['direct'])>.5 for t in b)
    assert all(abs(float(next(rows(f'phase106/area{i}.csv'))['visible_nopod'])-15661.44)<8 for i in (25,50,100))
    z=[t for t in rows('phase106/sites.csv') if t['id'].startswith('SQ')]
    assert len(z)==20 and all(float(t['ga5'])==0 for t in z)
    assert int(one('phase106/full25.csv',layer='paper_fill',case='orig')['chart_rank'])==45
    b=list(rows('phase107/tests.csv.gz'))
    r=[t for t in b if t['week']!='0']
    assert len(r)==1584 and min(float(t['gap']) for t in r)>5.34
    assert len(features('phase107/outlines.geojson'))==9
    assert all(float(q['U18'])<0 for q in rows('phase107/controls.csv'))
    z=list(rows('phase82/map_4512875f3.csv'))
    assert len(z)==128 and all(float(u['added_diff'])==0 for u in z)
    print('Full grid, two cross-checks of GA data, Site 2 and ship distances OK')
def thermal():
    t=one('phase108/lights.csv',target='True')
    h=one('phase18/cutout.csv.gz',row=t['row'],col=t['col'])
    close(float(h['ir']),float(t['centre']))
    # Independent tangent-plane check on phase 18's retained image.
    pixels=[(math.hypot(110.85*(float(r['lon'])-float(t['lon'])),
              110.58*(float(r['lat'])-float(t['lat']))),float(r['ir']))
              for r in rows('phase18/cutout.csv.gz')]
    peak=max(u for d,u in pixels if d<=1)
    back=median(u for d,u in pixels if 2<=d<=4)
    close(float(t['upper']),peak-back,.00001)
    q=get('phase108/control.csv.gz',keep='True')
    assert len(q)==1105 and len({(r['row'],r['col']) for r in q})==len(q)
    assert sum(float(r['upper'])>=float(t['upper']) for r in q)==498
    for name,expected in [('upper',[67,69]),('delta',[61,70])]:
        g=get('phase108/folds.csv',value=name)
        assert total(g,'n')==1105 and total(g,'n_background')==expected[0]
        for area,hits in zip([0,10],expected):
            assert int(one('phase108/recover.csv',value=name,area=area)['hits'])==hits
    assert float(one('phase108/pairing.csv',layer='i5',day=7)['rho'])>.94
    print('Thermal controls and held-out detections OK')
if __name__=='__main__':
    evidence();flight();line();viewer();ranking();geography();thermal()
    if '--tables' not in sys.argv:
        mdlinks();integrity()
    print('PASS')
