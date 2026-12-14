"""Test a fixed menu and finer continuous multi-start solutions. Full scores, including failures."""
from north import *
from scenarios import cases
import hashlib
def menu():
    south=cases()
    a=North()
    tests={}
    def add(key,spec):assert key not in tests;tests[key]=spec
    for tag,par in [('base',{}),('later',dict(phase='late')),('fall',dict(phase='late',rate=-1.)),('across',dict(phase='during')),
                    ('slow',dict(decel=60.)),('shift',dict(side=30.)),('mix',dict(decel=60.,side=30.)),
                    ('late_shift',dict(phase='late',rate=-1.,side=30.)),('late_mix',dict(phase='late',rate=-1.,side=30.,decel=60.))]:
        for typ in ['base','angle1']:
            add((tag if typ=='base' else tag+'_adjust'),North(south[typ],**par))
    for k,v in dict(map43=dict(detection='map43'),after=dict(detection='after'),north=dict(detection='north'),
         narrow=dict(along=2.,cross=2.),wide=dict(along=10.,cross=10.),xwide=dict(along=4.,cross=15.),
         loose=dict(along=12.,cross=12.,k_sigma=50.,b_sigma=10.),no_ga=dict(along=0.,cross=0.),
         no_radar=dict(along=0.,cross=0.,k_sigma=0.,b_sigma=0.),
         unweighted=dict(k_sigma=0.,b_sigma=0.),snap=dict(k0=516.,b0=285.),
         route=dict(k0=495.,b0=296.),angle_wide=dict(b_sigma=12.),angle_exact=dict(b0=289.03,b_sigma=2.32),
         n28=dict(fl0=280.),n301=dict(fl0=301.),n35=dict(fl0=350.),n37=dict(fl0=370.),
         tight_turn=dict(dur=100.),slow_turn=dict(dur=175.),slower_change=dict(dv=25.),
         first_out=dict(c1=0.),first_during=dict(c1=0.,phase='during'),
         first_later=dict(c1=0.,phase='late'),early_free=dict(r_hz=0.),
         holdT=dict(readings='skipTonly'),noRR=dict(readings='noR',r_hz=0.),
         first_out_shift=dict(c1=0.,side=30.),shift_tight=dict(side=15.),shift_wide=dict(side=60.),
         late_slow=dict(phase='late',rate=-1.,decel=60.),late_2000=dict(phase='late',rate=2000.),
         late_2600=dict(phase='late',rate=2600.),late_35=dict(phase='late',rate=-1.,fl0=350.)).items():add(k,North(**v))
    for met in ['group','clock','plusT','skipA','skip27','skip600','ordinary','book','all','noR']:
        if met!='group':add('obs_'+met,North(readings=met))
        add('shift_'+met,North(readings=met,side=30.))
    for k in ['NCEP','NCEP_wind','NCEP_temp','nominal','biasfit','all','R1200','ground','fl_end','wind_high','wind_low','no_wind',
              'maxtemp','mintemp','FL300','FL330','FL370','FL380','FL400','relax','pair','looseHz','slower','faster',
              'angle0','angle2','angle3','angle4',*['speed'+str(i) for i in range(5)],*['both'+str(i) for i in range(5)],
              *['hold_'+t for t in EVENTS if t!='2314']]:
        # FL300 is 300.896 hPa, just outside the NCEP comparison grid.
        add('S_'+k,North(south[k],fl0=301. if south[k].met else 300.))
    for k in ['FL300','FL330','FL370','FL380','FL400','nominal','NCEP','biasfit','all','slower','faster','pair']:
        c=south[k]
        for variant in ['base','angle1']:
            z=replace(c,free='angle',pivot=11400.) if variant=='angle1' else c
            if variant=='angle1' and k=='biasfit':continue
            add('X_'+k+('_adjust' if variant=='angle1' else ''),North(z,side=30.,fl0=301. if z.met else 300.))
    for k in ['fall','late_mix_adjust','late_shift_adjust']:
        add('grid_'+k,replace(tests[k],mid='grid'))
    return tests
def gridkeys():
    return ('base','base_adjust','later','fall','across','slow','shift','mix','late_shift','late_mix',
            'shift_adjust','late_shift_adjust','late_mix_adjust','across_adjust',
            'north','map43','first_out','first_later','S_NCEP','S_FL400','S_FL300','no_ga','obs_book','obs_plusT',
            'S_both1','S_speed3','S_hold_1941','X_FL400_adjust','shift_plusT','shift_book')
def digest():
    files=['signals.py','south.py','sat.py','field.py','fly.cpp','propagate.py','fit.py','north.py','ga_check.py','logon.csv','observations.csv']
    return hashlib.sha256(b''.join((ROOT/k).read_bytes() for k in files)).hexdigest()
def runall():
    ident=digest()
    tests=menu();rows=[];raw=[];store=CACHE/'joint';store.mkdir(exist_ok=True)
    now=time.time()
    for i,(key,n) in enumerate(tests.items()):
        m=hashlib.sha256((ident+str(asdict(n))+'fixed:3x2;free:3x9;v2;'+str(key in gridkeys())).encode()).hexdigest()[:12]
        fp=store/(key+m+'.csv')
        if fp.exists():a=pd.read_csv(fp)
        else:
            q=joint([23.,26.,29.,32.,34.,35.5,37.,38.5,40.],n,list(MODES),3,iterations=24,free_lat=True)
            u=best(q)
            g=q[q.flag==0].groupby('mode')
            detail=g.score.min()+1.e-4
            q['near']=(q.score<=q['mode'].map(detail))&(q.flag==0)
            u=u.copy();u['near']=q.groupby('mode').near.sum().reindex(u['mode']).values
            u['grid']=False
            if key in gridkeys():
                v=joint(np.arange(22.,41.01,.125),n,list(MODES),2,iterations=18)
                v['grid']=True
                a=pd.concat([u,v],ignore_index=True)
            else:a=u
            a['case']=key
            a.to_csv(fp.with_suffix('.tmp'),index=False)
            fp.with_suffix('.tmp').replace(fp)
        raw.append(a)
        b=best(a[~a.grid]).iloc[0]
        diff=best(a[a.grid]).score.min()-b.score if key in gridkeys() else np.nan
        print(key,round(time.time()-now,1),b['mode'],round(b.south,3),round(b.score,2),round(diff,4),flush=True)
    specs=[]
    for k,n in tests.items():
        d=asdict(n);c=d.pop('c')
        specs.append(dict(case=k,**d,**{'s_'+j:v for j,v in c.items()}))
    pd.DataFrame(specs).to_csv(ROOT/'north_cases.csv',index=False)
    z=pd.concat(raw,ignore_index=True)
    z[~z.grid].sort_values(['case','score']).to_csv(ROOT/'north_free.csv',index=False,float_format='%.7f')
    z[z.grid].sort_values(['case','mode','south']).to_csv(ROOT/'north_grid.csv.gz',index=False,float_format='%.6f',
                    compression=dict(method='gzip',mtime=0))
    print('total',len(tests),len(z),time.time()-now)
if __name__=='__main__':runall()
