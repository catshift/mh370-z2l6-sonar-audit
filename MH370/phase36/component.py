"""Independent implementation of the deterministic-limiting experiment, using peer priors as data."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent;CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'phase35'))
from bounds import common,principal,boxes,current,m,PREVIOUS,np,pd,lru_cache
from scipy.ndimage import label
import json,io
@lru_cache()
def metadata():
    f=m.entries()
    return json.loads(f['results/unblinded_summary.json']),pd.read_csv(io.BytesIO(f['results/residual_pockets.csv']))
@lru_cache()
def prior():
    f=json.loads(m.entries()['data/raw/ga_csiro/dstg_fig10_3_digitized.json'])
    d=common()
    a=np.interp(d['along'],f['lat'],f['p'],left=0,right=0)
    b=np.exp(-.5*(d['arc']/37.04)**2)
    before=a*b*m.A*(np.abs(d['arc'])<=111.12)
    return before/before.sum()
def components(prob,seen,top=10):
    d=common()
    # Density filter applies to the positive cells in the +/-40 NM band. Normalization uses +/-60.
    q=prob/m.A
    inside=(abs(d['arc'])<=74.08)&(q>0)
    q96=np.quantile(q[inside],.96)
    mask=inside&(q>=q96)
    cc,k=label(mask,structure=np.ones((3,3)))
    hist=np.bincount(cc.ravel(),weights=prob.ravel())
    a=np.bincount(cc.ravel(),weights=m.A.ravel())
    regs=[]
    for j in np.argsort(-hist):
        if j==0 or a[j]<15:continue
        v=cc==j
        w=prob[v]/prob[v].sum()
        x=m.X[v];y=m.Y[v]
        r=dict(rank=len(regs)+1,lon=(w@x),lat=(w@y),n=int(v.sum()),area=m.sumkm(v),
               w=x.min(),e=x.max(),s=y.min(),north=y.max(),mass=hist[j],
               cover=seen[v].mean(),dist=(w@d['arc'][v]))
        regs.append((r,v))
        if len(regs)>=top:break
    return regs
def report(n,kind,initial=None):
    f=common()
    p=prior()
    z=f['n']>=3
    scen={'original':f['caption'],'trace':f['traced'],'chart':np.where(principal()[1]&(m.Y< -33),principal()[0],f['traced'])}
    blocked=z|scen[kind]|current()
    if n=='pre':blocked=z|scen[kind]
    posterior=p*(~blocked)
    survive=posterior.sum()
    groups=components(posterior/survive,blocked)
    return survive,groups
def test():
    orig,_=metadata()
    out=[];mem={};keep={}
    d=common()
    f,o=principal()
    for timing in ['pre','post']:
        for kind in ['original','trace','chart']:
            remain,v=report(timing,kind)
            if kind=='original':
                expect=orig['models']['Model_A']['remaining_prior_mass_'+('pre_2025' if timing=='pre' else 'post_2026')]
                assert abs(remain-expect)<5.01e-6
                if timing=='post':assert len(v)==4
            for r,g in v:
                a=dict(timing=timing,source=kind,residual=remain,**r,
                    green=m.sumkm(g&f&o),on_map=m.sumkm(g&o),traced=m.sumkm(g&d['traced']),
                    prior_display=m.sumkm(g*d['frac']))
                out.append(a)
                if timing=='post' and kind=='original':
                    key='A'+str(r['rank']);mem[key]=g
                    row=boxes().query('id==@key').iloc[0]
                    for col,ref in [('mass','posterior_mass'),('area','area_km2'),('w','lon_min'),('e','lon_max'),('s','lat_min'),('north','lat_max'),('lat','centroid_lat'),('lon','centroid_lon')]:
                        tol={'area':.05001,'mass':.0000051}.get(col,.000501)
                        assert abs(r[col]-row[ref])<tol,(col,r[col],row[ref])
    np.savez_compressed(CACHE/'modelA.npz',**mem)
    a=pd.DataFrame(out)
    a.to_csv(HERE/'deterministic.csv',index=False,float_format='%.9f')
    print(a.query("timing=='post' and rank<=4")[['source','rank','lat','lon','area','mass','green','traced','prior_display']].round(4).to_string(index=False))
if __name__=='__main__':test()
