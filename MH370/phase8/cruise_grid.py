"""Cruise schedule stress test: coupled, constant or slowing Mach, level or step climbs."""
from cruise import *
from itertools import product
def plans():
    # No step in these schedules overlaps a measured burst. Times relative to 18 UTC.
    a={'L'+str(i):(float(i),()) for i in [300,320,330,340,350,360,370,380,390,400]}
    a.update(S1=(330.,((7100.,7700.,350.),(14400.,15000.,370.))),
             S2=(350.,((7100.,7700.,370.),(14400.,15000.,390.))),
             S3=(370.,((14400.,15000.,390.),)),
             S4=(350.,((14400.,15300.,390.),)),
             S5=(300.,((7100.,8300.,350.),(14400.,15300.,390.))),
             S6=(350.,((19100.,20000.,390.),)))
    return a
def build(tag='L350',slow=0.,family='angle1',fuel=15.,test='normal'):
    fl,changes=plans()[tag]
    e=design('shift','none',family)
    if test=='late':
        alt=baseline('late_mix_adjust')
        e=replace(alt,n=replace(alt.n,c=e.n.c))
    if test=='direct':e=replace(e,n=replace(e.n,side=0.))
    o=e.n.c
    c=replace(o,fl=fl)
    n=e.n
    if test=='T':n=replace(n,readings='plusT')
    if test=='first':n=replace(n,c1=0.)
    if test=='second':c=replace(c,hold='2314')
    if test=='R':c=replace(c,final='7820')
    if test=='NCEP':c=replace(c,met=1);n=replace(n,fl0=301.)
    if test=='nominal':c=replace(c,plus=0)
    if test=='hz-':c=replace(c,bias=-4.)
    if test=='hz+':c=replace(c,bias=4.)
    if test=='limit':c=replace(c,vmin=.68,vmax=.87)
    if test=='wide':c=replace(c,bfo_scale=12.);n=replace(n,c1=12.,r_hz=12.)
    if test=='through':n=replace(n,phase='during')
    if test=='F100':n=replace(n,dur=100.)
    if test=='F175':n=replace(n,dur=175.)
    e=replace(e,n=replace(n,c=c))
    s=Flight(e,changes,slow,fuel)
    if test=='cool':s=replace(s,temperature=0.)
    if test=='low':s=replace(s,initial=F0-1000.)
    if test=='high':s=replace(s,initial=F0+1000.)
    if test=='lean':s=replace(s,scale=.98)
    if test=='rich':s=replace(s,scale=1.02)
    return s
def designs():
    gen={}
    def add(a,b,c,d,g='normal'):
        k=f'{a}_{int(round(1000*b)):03}_{c}_{int(d):02}_{g}'
        gen[k]=dict(tag=a,slow=b,family=c,fuel=d,test=g)
    for a,b,c,d in product(plans(),(0.,.035),('base','angle1','both1'),(0.,15.)):add(a,b,c,d)
    for c,g in product(('base','angle1','both1'),('first','second','T','R','late','through','direct','F100','F175',
                   'NCEP','nominal','hz-','hz+','limit','wide','cool','low','high','lean','rich')):
        add('L350',0.,c,15.,g)
    for a,b,c,d in product(['L350','L390'],(0.,.035),('base','angle1','both1'),(7.,25.)):add(a,b,c,d)
    for a,b,c in product(['L350','L390'],(.015,.05),('base','angle1','both1')):add(a,b,c,15.)
    for c in ['angle0','angle2','angle3','angle4','speed0','speed1','speed2','speed3','speed4',
              'both0','both2','both3','both4']:
        add('L350',0.,c,15.)
    return gen
def main():
    store=CACHE/'schedule';store.mkdir(exist_ok=True)
    src=digest()+''.join(hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in (
            'early.py','predictive.py','cruise.py','boeing.py','table4.csv','cruise_grid.py'))
    t0=time.time()
    rows=[];config=[]
    for i,(k,d) in enumerate(designs().items()):
        h=build(**d)
        c=asdict(h)
        config.append(dict(case=k,**d,fl=h.e.n.c.fl,steps=str(h.steps),definition=json.dumps(c,separators=(',',':'))))
        tag=hashlib.sha256((src+str(c)).encode()).hexdigest()[:16]
        path=store/(tag+'.csv')
        if path.exists():a=pd.read_csv(path)
        else:
            a=best(fit(h))
            a.to_csv(path.with_suffix('.tmp'),index=False)
            path.with_suffix('.tmp').replace(path)
        a['case']=k
        rows.append(a)
        if i%5==0:
            b=a.iloc[0]
            print(k,i,round(time.time()-t0,1),b['mode'],round(b.south,3),round(b.score,3),round(b.slack,1),flush=True)
    specs=pd.DataFrame(config)
    specs.to_csv(ROOT/'cruise_cases.csv',index=False)
    q=pd.concat(rows,ignore_index=True).merge(specs.drop(columns='definition'),on='case',validate='m:1')
    q.to_csv(ROOT/'cruise_by_mode.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    b=best(q,('case',))
    b.to_csv(ROOT/'cruise_best.csv',index=False,float_format='%.8f')
    print(len(q),len(b),time.time()-t0)
if __name__=='__main__':main()
