"""Geodesic offsets along the GA reference and a timing model. Areas in equal-area km."""
from pathlib import Path
import sys,numpy as np,pandas as pd,shapely as sh,time
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'.cache';CACHE.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'phase9'))
import grid as arc
sys.path.insert(0,str(ROOT.parent/'phase6'))
import strips as st
from proximity import base,shapes as cov
GEOD=arc.GEOD
FOCUS=(35.25,37.)
WIDTHS=(10,15,25,45)
ANGLES=np.arange(0,360,.2)
def points(x,y):return np.column_stack(base.xy(x,y))
def circle(x,y,r):
    a,b,_=GEOD.fwd(np.full_like(ANGLES,x),np.full_like(ANGLES,y),ANGLES,np.full_like(ANGLES,r*1852.))
    return sh.Polygon(points(a,b))
@lru_cache(None)
def computed(ft):
    s=np.arange(3000,4101)*.01
    x=np.array([base.arc(-l,ft) for l in s])
    return s,x
def pos(s,r,ft=-1):
    s,r=np.broadcast_arrays(np.asarray(s,float),np.asarray(r,float))
    if ft<0:return arc.pos(s,r)
    a,b=computed(ft)
    def at(v):return np.interp(v,a,b)
    assert s.min()>a.min()+.02 and s.max()<a.max()-.02
    az=GEOD.inv(at(s+.015),-s-.015,at(s-.015),-s+.015)[0]
    return GEOD.fwd(at(s),-s,az+90.,r*1852.)[:2]
def band(s1,s2,r1,r2,ft=-1,h=.0025):
    s=np.linspace(s1,s2,round((s2-s1)/h)+1)
    r=np.linspace(r1,r2,round((r2-r1)*4)+1)
    u,v=np.broadcast_arrays(s[:,None],r)
    def loop(t):return np.r_[t[:-1,0],t[-1,:-1],t[:0:-1,-1],t[0,:0:-1]]
    p=sh.Polygon(points(*pos(loop(u),loop(v),ft)))
    assert p.is_valid,(s1,s2,r1,r2,ft,sh.is_valid_reason(p))
    return p
@lru_cache(None)
def lens():
    a=cov('OI18')
    return [('traced',a),('shrink',a.buffer(-2)),('grow',a.buffer(2)),('withShip',a.union(cov('ship25')))]
@lru_cache(None)
def footprint():
    a=sh.box(st.LEFT,st.TOP-st.height*st.step,st.LEFT+st.width*st.step,st.TOP)
    p=sh.transform(sh.segmentize(a,.0025),base.xy,interleaved=False)
    sh.prepare(p)
    return p
def stats(m,p,full=True):
    def count(g):
        seen,inside=m.calc(g)
        outside=0. if footprint().covers(g) else g.difference(footprint()).area
        assert seen<=inside+1.e-7
        return g.area,seen,max(0.,inside-seen)+outside,inside,outside
    area,seen,gap,inside,outside=count(p)
    d=dict(area=area,seen=seen,blank=gap,inside=inside,outside=outside,area_residual=area-inside-outside)
    for key,obj in lens()[:4 if full else 1]:
        r=p.difference(obj)
        n,v,h,i,o=count(r)
        d[key]=h
        if key=='traced':
            d['outside18']=n;d['seenOutside18']=v
    return d
def sites():
    q=pd.read_csv(ROOT.parent/'phase9/site_hits.csv')
    t=q.assign(hit=q.ever/q.n).groupby(['site','lon','lat','arc_s','r_nm']).hit.agg(['min','max']).reset_index()
    return t
def offsets():
    s=np.arange(3200,4001)/100.
    x=arc.arc(s)
    meas=base.error(x,-s,np.full(len(s),40000.))
    w=pd.DataFrame(dict(s=s,ga=x,bto_error_us=meas))
    for ft in [0,20000,40000]:
        u=pos(s,0.,ft)[0]
        t,d=arc.offset(u,-s)
        w[f'lon_{ft}']=u
        w[f's_{ft}']=t
        w[f'r_{ft}']=d
    w.to_csv(ROOT/'arc_deltas.csv',index=False,float_format='%.7f')
    print(w[['bto_error_us','r_0','r_20000','r_40000']].agg(['min','mean','max']).round(3),flush=True)
def one(phase):
    m=st.Measure(phase)
    start=time.perf_counter()
    t=[];b=[];q=[]
    for ft in ([-1,40000,20000,0] if not phase else [-1]):
        for w in WIDTHS:
            t.append(dict(phase=phase,ft=ft,w=w,**stats(m,band(*FOCUS,-w,w,ft))))
            print('whole',phase,ft,w,round(time.perf_counter()-start,2),round(t[-1]['traced'],3),flush=True)
    if phase==0:
        for s in np.arange(33.,39.,.25):
            for a,z in zip([-45,-25,-15,-10,0,10,15,25],[-25,-15,-10,0,10,15,25,45]):
                p=band(s,s+.25,a,z)
                b.append(dict(phase=phase,s1=s,s2=s+.25,r1=a,r2=z,**stats(m,p)))
            print('bin',phase,s,round(time.perf_counter()-start,2),flush=True)
    named=['A80','A83','S3415','S3493','S3774','G1887','G2009','G2333','G2143','G2136','east1','west1a','west1b','review','flight37','slope34']
    for r in sites().itertuples():
        if phase and r.site not in named:continue
        if not phase and r.site not in named and r.site.startswith('G'):continue
        for w in (5,10,25,40):
            p=circle(r.lon,r.lat,w)
            q.append(dict(phase=phase,site=r.site,w=w,**stats(m,p,not phase)))
    for name,rows in [('bands',t),('bins',b),('discs',q)]:
        if rows:pd.DataFrame(rows).to_csv(CACHE/f'{name}_{phase}.csv',index=False,float_format='%.8f')
    print('done',phase,round(time.perf_counter()-start,2),flush=True)
def combine():
    for k in ['bands','bins','discs']:
        vals=pd.concat([pd.read_csv(f) for f in sorted(CACHE.glob(k+'_?.csv'))],ignore_index=True)
        if k=='discs':vals=vals.merge(sites(),on='site',validate='many_to_one')
        if k=='bins':assert len(vals)==24*8
        if k=='bands':assert len(vals)==24
        for col in ['traced','blank','grow','shrink','withShip']:
            vals[col+'_pct']=vals[col]/vals.area*100
        for i,j in [('grow','traced'),('traced','shrink'),('shrink','blank'),('withShip','traced')]:
            assert (vals[i]-vals[j]).max()<.05,(i,j,(vals[i]-vals[j]).max())
        vals.to_csv(ROOT/f'{k}.csv',index=False,float_format='%.8f')
    a=pd.read_csv(ROOT/'bands.csv').query("phase==0 and ft==-1")
    b=pd.read_csv(ROOT/'bins.csv').query("s1>=35.25 and s2<=37")
    for r in a.itertuples():
        g=b[(b.r1>=-r.w)&(b.r2<=r.w)]
        for k in ('area','seen','blank','traced','grow','shrink','withShip'):
            delta=abs(g[k].sum()-getattr(r,k))
            assert delta<.15,(r.w,k,delta)
    print('sum checks OK')
if __name__=='__main__':
    for word in sys.argv[1:] or ['arc','0','1','2','sum']:
        if word=='arc':offsets()
        elif word=='sum':combine()
        else:one(int(word))
