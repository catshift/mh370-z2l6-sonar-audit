"""Score reconstruction, interventions and leverage, conditional on the upstream grid."""
from targets import *
from scipy.stats import norm,t as student
from scipy.special import softmax
from scipy.optimize import brentq
MODES=['const_true_track','single_turn','const_true_heading']
W=np.array([.45,.40,.15])
BTO=datum('bto_bfo_unblind')
MU=np.array([BTO['by_mode_solvers'][k]['tempered_smc']['arc7_lat_p50'] for k in MODES])
STD=np.array([.40,.85,.35])
def loge(method):
    return np.array([BTO['model_comparison'][method+'_log_evidence'][k] for k in MODES])
def df74():return pd.read_csv(P74/'cells.csv.gz')
def ingredients(g,tails=True):
    eof=datum('eof_energy_bounds')['mc_envelope_model_a_ncep']
    centre=[eof[k]['cross_arc']['p50_nm'] for k in ('spiral_dive','rat_only_glide')]
    wa=datum('wa_beach_unblind')['model_c_bayes']['primary_on_model_a']
    wind=datum('windage_backtrack_unblind')['model_b_preregistered']
    b=datum('barnacle_sst_unblind')['targets']['Extended_ATSB_DeDeckker_24_18_25']['C']
    ar=datum('argo_seal_sst_unblind')['model_c_primary_kn1982_io']['dlat_combined_local']['est']
    lat,d=g.lat.to_numpy(),g.d.to_numpy()
    pdf=student(df=3).pdf if tails else norm.pdf
    def f(mu,sd):return pdf((lat-mu)/sd)/sd
    modes=np.vstack([f(m,s) for m,s in zip(MU,STD)])
    eff=np.hypot(b['sd_lat'],ar)
    vals=dict(bto=W@modes,
        eof=norm.pdf(d[:,None],centre,[5.6,14.])@np.array([.75,.25]),
        wa=np.maximum(.05 if tails else 1.e-6,np.interp(lat,wa['lats'][::-1],wa['bf_vs_best'][::-1])),
        wind=f(wind['combined_mean_lat'],wind['combined_sd_lat']),barn=f(b['mean_lat'],eff))
    return vals,modes
def weight(g,terms,field,omit=()):
    out=g.area.to_numpy()*np.maximum(1.e-6,np.asarray(g[field] if isinstance(field,str) else field))
    for k,v in terms.items():
        if k not in omit:out*=v
    return out
def normalize(a):return a/a.sum()
def selected(g,v,k=10,r=15):
    pts=xyz(g.lon.values,g.lat.values)
    top=[];ok=np.ones(len(g),bool)
    for i in np.argsort(-v):
        if not ok[i]:continue
        top.append(int(i))
        if len(top)>=k:break
        ok&=np.linalg.norm(pts-pts[i],axis=1)>=2*R*np.sin(.5*r/R)
    return np.array(top)
def neighbors(g,idx,r=8):
    p=xyz(g.lon.values,g.lat.values)
    return sep(np.linalg.norm(p[None]-p[idx,None],axis=2))<=r
def readout(g,v,idx):
    m=neighbors(g,idx)
    return g.iloc[idx].assign(rowid=idx,rank=np.arange(1,len(idx)+1),score=v[idx],
        box_n=m.sum(axis=1),box_area=m@g.area.to_numpy(),box_weight=m@v)
def verify(g):
    terms,modes=ingredients(g)
    model=normalize(weight(g,terms,'caption_coarse'))
    other=normalize(weight(g,ingredients(g,False)[0],'caption_coarse'))
    loo=np.stack([normalize(weight(g,terms,'caption_coarse',[omit])) for omit in terms])
    mean=loo.mean(axis=0)
    idx=selected(g,model)
    q=readout(g,model,idx).reset_index(drop=True)
    q['loo']=mean[idx]
    q['stable']=np.sum([neighbors(g,selected(g,p),15.)[:,idx].any(axis=0) for p in loo],axis=0)
    attrs={'cell_posterior_share':('score',5),'robust_posterior_share':('box_weight',5),
       'loo_mean_cell_share':('loo',5),'lat':('lat',4),'lon':('lon',4),'cell_km2':('area',1),
       'd_cross_nm':('d',2),'box_km2':('box_area',1),'mean_depth_m':('z',0),
       'max_slope_deg':('maxs',1),'mean_slope_deg':('slope',1),'mosaic_imaged_pct':('mosaic',1),
       'oi2018_covered_pct':('caption',1),'oi2526_cleared_pct':('boat',1),'survival_prob':('caption_coarse',4)}
    checks=[]
    for a,(b,r) in attrs.items():
        for i in range(10):
            calc=q.loc[i,b];ref=top.loc[i,a]
            checks.append(dict(rank=i+1,name=a,expected=ref,result=calc,decimals=r,match=round(float(calc),r)==ref))
    for name,v in [('model_b',model),('model_a',other),('model_c_loo',mean)]:
        b=audit['model_summary'][name+'_mean_lat']
        checks.append(dict(rank=0,name=name,expected=b,result=g.lat@v,decimals=3,match=round(g.lat@v,3)==b))
    checks=pd.DataFrame(checks)
    print('numeric checks',len(checks),int(checks.match.sum()),'\n',checks[~checks.match].head(12).to_string(index=False))
    checks.to_csv(P74/'checks.csv',index=False,float_format='%.10f')
    u=neighbors(g,idx).sum(axis=0)
    print('overlap cells',sum(u>1),'distinct',sum(u>=1),'sum',sum(u),'area',g.area[u>=1].sum(),'weight',model[u>=1].sum())
    assert np.array_equal(q.stable.to_numpy(),top.loo_stability.str[0].astype(int).to_numpy())
    q.to_csv(P74/'ten.csv',index=False,float_format='%.10f')
    return idx
def study(g,idx):
    terms,modes=ingredients(g)
    close=neighbors(g,idx,15.)
    boxes=neighbors(g,idx)
    rows=[];detail=[]
    def add(label,method,v):
        v=normalize(v);ix=selected(g,v)
        d=readout(g,v,ix)
        mm=neighbors(g,ix)
        rows.append(dict(map=label,method=method,first=ix[0],lon=g.lon.iloc[ix[0]],lat=g.lat.iloc[ix[0]],first_score=v[ix[0]],
             mean=g.lat@v,macro34=v[(g.lat< -34)&(g.lat>=-35)].sum(),macro37=v[(g.lat< -37)&(g.lat>=-38)].sum(),
             original_near=close[:,ix].any(axis=1).sum(),same=len(set(idx)&set(ix)),fixed_mass=v[boxes.any(axis=0)].sum(),
             new_mass=v[mm.any(axis=0)].sum(),t1_rank=1+np.sum(v>v[idx[0]]),t1_weight=v[idx[0]],t3_weight=v[idx[2]]))
        detail.append(d[['band','key','rank','rowid','lon','lat','d','score','box_weight','box_area','slope','maxs','fine','chart','ins','boat']].assign(map=label,method=method))
    for field in ['caption_coarse','caption_fine','chart_coarse','chart_fine','trace_fine','trace_coarse',
                  'chart_alpha','fine_ship0','fine_ship3','fine_ship8','caption_flat','fine_flat','caption_dep','fine_dep']:
        add(field,'fixed',weight(g,terms,field))
    for field in ['caption_coarse','chart_fine','trace_fine','fine_flat']:
        mult=weight(g,terms,field,['bto'])
        for nm,w in [('equal',np.ones(3)/3),('smc',softmax(loge('smc'))),('grid',softmax(loge('grid'))),*zip(MODES,np.eye(3))]:
            add(field,nm,mult*(w@modes))
        for omit in terms:add(field,'minus_'+omit,weight(g,terms,field,[omit]))
    a=pd.DataFrame(rows)
    a.to_csv(P74/'options.csv',index=False,float_format='%.10f')
    pd.concat(detail).to_csv(P74/'choices.csv',index=False,float_format='%.10f')
    print(a[a.method.isin(['fixed','equal','smc','grid'])][['map','method','lat','lon','mean','original_near','same','t1_rank','macro34','macro37','fixed_mass']].round(4).to_string(index=False))
def pathstudy(g):
    terms,modes=ingredients(g)
    samples=[];jumps=[]
    for field in ('caption_coarse','chart_fine','trace_fine','fine_flat'):
        mult=weight(g,terms,field,['bto'])
        for m in ['smc','grid']:
            def score(f):
                w=softmax(np.log(W)+f*loge(m))
                return w,mult*(w@modes)
            prev=None
            for f in np.linspace(0,1,1001):
                w,v=score(f);i=int(v.argmax())
                if prev is not None and prev!=i:
                    def gap(z):
                        p=score(z)[1]
                        return p[prev]-p[i]
                    crit=brentq(gap,f-.001-1.e-12,f+1.e-12)
                    t,uv=score(crit)
                    jumps.append(dict(field=field,evidence=m,exponent=crit,first=prev,second=i,
                       ctt=t[0],st=t[1],cth=t[2],margin=uv.max()/uv[prev]-1,
                       x1=g.lon.iloc[prev],y1=g.lat.iloc[prev],x2=g.lon.iloc[i],y2=g.lat.iloc[i],
                       step=dist(g.lon.iloc[prev],g.lat.iloc[prev],g.lon.iloc[i],g.lat.iloc[i])))
                prev=i
                if round(1000*f)%10==0:
                    u=normalize(v)
                    samples.append(dict(field=field,evidence=m,exponent=f,ctt=w[0],st=w[1],cth=w[2],
                       first=i,lon=g.lon.iloc[i],lat=g.lat.iloc[i],share=u[i],mean=g.lat@u,
                       north=u[(g.lat< -34)&(g.lat>=-35)].sum(),south=u[(g.lat< -37)&(g.lat>=-38)].sum()))
    p=pd.DataFrame(jumps)
    print(p.round(5).to_string(index=False))
    p.to_csv(P74/'switches.csv',index=False,float_format='%.11f')
    pd.DataFrame(samples).to_csv(P74/'exponent.csv',index=False,float_format='%.10f')
if __name__=='__main__':
    g=df74()
    idx=verify(g);study(g,idx);pathstudy(g)
