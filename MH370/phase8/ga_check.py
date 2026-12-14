"""Check GA's 'indicative' public map against its 2024 copy, ACARS, the report text and Boeing.
No time data are encoded in the path vertices. Only the indicated times in cited sources are used.
"""
from propagate import *
import ga_public as ga
from zipfile import ZipFile
import xml.etree.ElementTree as ET
from scipy.optimize import brentq
from itertools import product
def coord(x,y):
    conv=lambda q:int(q//10000)+(q//100%100)/60+(q%100)/3600
    return conv(x),conv(y)
VAMPI=coord(973508,61056)
MEKAR=coord(962928,63014)
NILAM=coord(955836,64523)
IGOGU=coord(942500,73101)
WMKB=coord(1002328,52758)
WMKB2=coord(1002329.995,52802.905)
def nm(x,y):return GEOD.inv(*x,*y)[2]/1852.
def forward(x,b,d):return GEOD.fwd(*x,b,d*1852.)[:2]
def lines():return {k['attributes']['OID']:k['geometry']['paths'] for k in ga.features('RADAR_Polylines',True)}
def verify():
    p=ga.fetch('capkl.xlsx',ga.CAP)
    assert ga.digest(p)=='d98670e105275ee15a1a370d51a9bb2017ab1dfe3ff34fdc10ef42dfbf8af27b'
    # Parse embedded public data as XML text, never execute macros or spreadsheet formulas.
    with ZipFile(p) as z:
        ss=[''.join(a.itertext()) for a in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('.//{*}si')]
        a=ET.fromstring(z.read('xl/worksheets/sheet2.xml'))
        s=[''.join(ss[int(c.findtext('{*}v'))] if c.get('t')=='s' else str(c.findtext('{*}v') or '') for c in r.findall('{*}c')) for r in a.findall('.//{*}row')]
    d=json.loads('\n'.join(s))
    raw=lines()
    out=[]
    for k,t in enumerate(d['features'],start=1):
        p=t['geometry']['paths'];q=raw[k]
        assert len(p)==len(q)
        for j,(u,v) in enumerate(zip(p,q)):
            assert np.array_equal(u,v)
            a=np.array(u)
            out.append(dict(oid=k,part=j,n=len(u),same_xyz=1,start_x=a[0,0],start_y=a[0,1],end_x=a[-1,0],end_y=a[-1,1]))
    df=pd.DataFrame(out)
    assert df.n.sum()==502
    df.to_csv(ROOT/'ga_segments.csv',index=False,float_format='%.9f')
    print(df.groupby('oid').n.sum().to_dict())
def refpoints():
    q=pd.read_csv(ROOT/'radar_map.csv')
    a=q.iloc[14]
    first,last=[tuple(p[:2]) for p in lines()[1][0]]
    ga_point=tuple(ga.features('RADAR_Points')[-1]['geometry']['coordinates'])
    prefs={'GA_line':last,'GA_point':ga_point,'map43':(a.lon_last,a.lat_last),
           'map41':tuple(q.iloc[0][['lon_last','lat_last']]),'after':forward(MEKAR,GEOD.inv(*MEKAR,*NILAM)[0],10),
           'north':forward(MEKAR,0.,10.),'MEKAR':MEKAR}
    return {'GA':first,'fan':(a.lon_early,a.lat_early)},prefs
def compare():
    early,end=refpoints()
    rows=[]
    for (name,p),(old,q) in product(end.items(),early.items()):
        t0,t1,t2=110.257,925.,1332.207
        a,b,d=GEOD.inv(*q,*p)
        f=lambda t:forward(q,a,d/1852*(t-t0)/(t2-t0))
        x,y=f(t1)
        z=brentq(lambda t:nm(f(t),WMKB)-195,t0,t2)
        r=dict(start=old,end=name,x=p[0],y=p[1],az=a%360,end_course=(b+180)%360,distance=d/1852,
               avg_kt=d/(t2-t0)/KTS,delta_Boeing=d/1852-173.5,
               mek_nm=nm(p,MEKAR),mek_az=GEOD.inv(*MEKAR,*p)[0]%360,ga_km=nm(p,end['GA_line'])*1.852,
               airport_1822=nm(WMKB,p),airport_1815=nm(WMKB,(x,y)),x1815=x,y1815=y,sec195=z,utc195=utc(z),
               sensitivity_base=nm(WMKB2,(x,y))-nm(WMKB,(x,y)))
        for kt,hd in [(516,285),(495,296),(508,289)]:
            r[f'back_{kt}_{hd}']=nm(WMKB,forward(p,hd+180,407*kt/3600))
        rows.append(r)
    z=pd.DataFrame(rows)
    z.to_csv(ROOT/'ga_range.csv',index=False,float_format='%.8f')
    print(z[z.start=='GA'][['end','x','y','az','distance','avg_kt','mek_nm','airport_1822','airport_1815','back_516_285','utc195']].round(3).to_string(index=False))
    # Stress the time and speed assumptions independently. The lines are schematic, not fixes at t1.
    alt=[]
    p=end['GA_line']
    for k,v,dt,r in product([470.,495.,508.,516.,530.],[280.,285.,290.,296.,300.],[395.,407.,417.],[WMKB,WMKB2]):
        target=forward(p,v+180,k*dt/3600)
        alt.append(dict(end='GA_line',kt=k,course=v,elapsed=dt,old_arp=int(r==WMKB),nm=nm(r,target)))
    t=pd.DataFrame(alt)
    t.to_csv(ROOT/'ga_reappear.csv',index=False,float_format='%.6f')
    print('backward 150 variants',t.nm.min(),t.nm.max())
def last():
    a=pd.read_csv(ROOT/'acars_input.csv').iloc[-1]
    ga_pt=tuple(ga.features('ACARS_Points')[0]['geometry']['coordinates'])
    print('ACARS differences km',np.round([nm(ga_pt,pt)*1.852 for pt in [(a.lon,a.lat),(a.table_lon,a.table_lat)]],4))
if __name__=='__main__':verify();compare();last()
