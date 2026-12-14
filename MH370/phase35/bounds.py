"""Finite-grid certificate based on published bounding boxes and rounded count constraints."""
from pathlib import Path
import sys,io
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase34'))
from reports import common,cover,principal,ground,p,m,cart,coords,sh,interior
from reports import CACHE as PREVIOUS
import pandas as pd,numpy as np
from scipy.ndimage import distance_transform_edt
from functools import lru_cache
CACHE=HERE/'.cache'; CACHE.mkdir(exist_ok=True)
@lru_cache()
def boxes():
    a=pd.read_csv(io.BytesIO(m.entries()['results/residual_pockets.csv']))
    a['id']=[w.model.split('_')[1]+str(w.rank) for w in a.itertuples()]
    assert len(a)==a.id.nunique()==24
    # The three-decimal extrema are exactly the centers of this hundredth-degree grid.
    assert np.allclose(a[['lat_min','lat_max','lon_min','lon_max']].values*100%1,.5)
    return a
def limits(w):
    y=np.flatnonzero((m.y>=w.lat_min-.0005)&(m.y<=w.lat_max+.0005))
    x=np.flatnonzero((m.x>=w.lon_min-.0005)&(m.x<=w.lon_max+.0005))
    return np.s_[y[0]:y[-1]+1,x[0]:x[-1]+1]
def requirement(w):
    b=limits(w)
    weights=m.A[b]
    # Satisfying the rounded area requires at least this many cells even if all are maximal.
    lo=int(np.ceil((w.area_km2-.0500001)/weights.max()))
    hi=int(np.floor((w.area_km2+.0500001)/weights.min()))
    nc=int(np.ceil(lo*max(0,1-w.frac_covered_any-.000500001)))
    assert hi>=lo and nc<=lo
    return dict(id=w.id,model=w.model,rank=w.rank,lon=w.centroid_lon,lat=w.centroid_lat,
                s=w.lat_min,n=w.lat_max,w=w.lon_min,e=w.lon_max,area=w.area_km2,
                published_fraction=w.frac_covered_any,possible_cells_min=lo,possible_cells_max=hi,
                minimum_blanks=nc,min_missing_km2=weights.min()*nc)
@lru_cache()
def current():
    return np.load(PREVIOUS/'ships.npz')['current']
def evaluate():
    d=common();in_arc=abs(d['arc'])<=40*1.852
    old=d['n']>=3
    any_new=current();tr=d['traced']
    fill,im=principal()
    out=[]; tests=[]
    for w in boxes().itertuples():
        b=limits(w);u=requirement(w);k=u['minimum_blanks'];area=m.A[b]
        box=in_arc[b];f=d['frac'][b]
        base=(~any_new[b])&(~old[b])&box
        cap_free=base&~d['caption'][b]
        trace_free=base&~tr[b]
        report=im[b]&fill[b]
        report_free=base&~report
        def a(q):return (q*area).sum()
        n_cap=int(cap_free.sum());n_trace=int(trace_free.sum());n_report=int(report_free.sum())
        # Consistency control against the original polygon. This is necessary, not sufficient.
        assert n_cap>=k,(w.id,k,n_cap)
        # Number of unpainted cells anywhere in the box is an upper bound on the number
        # available within any possible connected subregion. Consider off-chart as unpainted.
        u.update(box_area=a(box),chart_support=a(im[b]&box)/a(box),
                 published_blanks=n_cap,trace_blanks=n_trace,chart_blanks=n_report,
                 trace_shortfall=max(k-n_trace,0),chart_shortfall=max(k-n_report,0),
                 trace_min_cover=max(0,1-n_trace/u['possible_cells_min']),
                 chart_min_cover=max(0,1-n_report/u['possible_cells_min']),
                 cap_km2=a(cap_free),trace_km2=a(trace_free),chart_km2=a(report_free),
                 fine_trace_km2=a(box*~tr[b]*~any_new[b]*(1-f)),fine_chart_km2=a(box*~report*~any_new[b]*(1-f)),
                 fine_chart_noAIS_km2=a(box*~report*(1-f)),fine_full_box_km2=a(~report*(1-f)))
        out.append(u)
        for name,source in [('published',d['caption'][b]),('traced',tr[b]),('chart',report),('none',np.zeros(box.shape,bool))]:
            for useAIS in [True,False]:
                for clip in [True,False]:
                    q=~source
                    if useAIS:q=q&~any_new[b]
                    if clip:q=q&box
                    for product,mask in [('z9',old[b]),('third',f>=.33),('complete',f==1),('none',f<0)]:
                        c=q&~mask
                        tests.append(dict(id=w.id,map=name,ships=useAIS,clip=clip,first=product,
                            blanks=int(c.sum()),area=a(c),deficit=max(0,k-c.sum()),possible=c.sum()>=k))
    t=pd.DataFrame(out)
    t.to_csv(HERE/'test.csv',index=False,float_format='%.8f')
    pd.DataFrame(tests).to_csv(HERE/'conditions.csv',index=False,float_format='%.8f')
    print(t.query('chart_shortfall>0 or trace_shortfall>0')[['id','minimum_blanks','published_blanks','trace_blanks','chart_blanks','chart_min_cover','fine_chart_noAIS_km2','fine_full_box_km2']].round(3).to_string(index=False),flush=True)
def sensitivity():
    d=common()
    old=d['n']>=3;clip=abs(d['arc'])<=40*1.852
    peers=clip&~old&~current()
    final=[]
    for n in (10,11,18):
        for color,closing,f,ins in cover(n):
            # Erode positive cover only. The band is sampled at neighboring cell centers.
            dist=distance_transform_edt(f&ins,sampling=(1.11,.90))
            for k in (0,1,2,3,5,8):
                visible=dist>k
                for w in boxes().itertuples():
                    b=limits(w);z=requirement(w);r=z['minimum_blanks']
                    c=~visible[b];a=m.A[b]
                    full=c&(d['frac'][b]<1)
                    p1=c&peers[b]
                    final.append(dict(id=w.id,n=n,color=color,closing=closing,erosion=k,
                        same=int(p1.sum()),margin=r-int(p1.sum()),full_worst=int(full.sum()),
                        worst_margin=r-int(full.sum()),full_fine=((1-d['frac'][b])*c*a).sum(),
                        same_fine=((1-d['frac'][b])*c*clip[b]*~current()[b]*a).sum()))
    t=pd.DataFrame(final)
    t.to_csv(HERE/'sensitivity.csv',index=False,float_format='%.6f')
    print(t.query('n==18 and id in ["C1","A2","A3"]').groupby(['id','erosion']).agg(
        min9=('same','min'),max9=('same','max'),max_full=('full_worst','max'),min_margin=('worst_margin','min'),
        maxkm2=('full_fine','max')).round(1).to_string(),flush=True)
if __name__=='__main__':evaluate();sensitivity()
