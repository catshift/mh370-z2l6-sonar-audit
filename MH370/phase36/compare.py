"""Model transfer across different 2018 chart masks. Probabilities are conditional weights, not validated."""
from component import *
from bounds import limits
import shapely as sh
@lru_cache()
def terrain():
    with np.load(CACHE/'terrain.npz') as z:return dict(z)
@lru_cache()
def proxy():
    with np.load(PREVIOUS/'ships.npz') as z:return dict(z)
@lru_cache()
def influence():
    gx,gy=m.metre(m.X,m.Y)
    out=[]
    # The relative weights, sigmas and background floor are assumptions of the external paper.
    for x,y,s in [(92.8,-35.6,28.),(92.6,-34.7,30.),(91.8,-35.3,30.)]:
        a,b=m.metre(x,y)
        out.append(np.exp(-.5*((gx-a)**2+(gy-b)**2)/(1000*s)**2))
    return out
@lru_cache()
def weathering(setting):
    t=terrain()
    s=np.nan_to_num(t['slope'],nan=8.);r=np.nan_to_num(t['tri'],nan=40.)
    if setting=='flat':return np.ones_like(r)
    return np.exp(-(np.maximum(s-5,0)/12)**2-r/120)
def prior_joint(floor=.05,weights=(.65,.2,.15)):
    pk=prior()
    if floor==1.:return pk
    drift=sum(k*t for k,t in zip(weights,influence()))
    pr=pk*(floor+(1.-floor)*drift/drift.max())
    return pr/pr.sum()
def coverage2018(model):
    u=common();green,ok=principal()
    if model=='caption':return u['caption']
    if model=='trace':return u['traced']
    if model=='chart':return np.where(ok&(m.Y< -33),green,u['traced'])
    if model=='chart_local':return np.where(ok&(m.Y< -33),green,u['caption'])
    if model=='intersection':return green&ok&u['traced']
    raise ValueError(model)
def run_model(model,source='caption',use='current',floor=.05,ground='real',old='binary',weights=(.65,.2,.15)):
    d=common();t=terrain()
    z9=d['n']>=3
    mask=coverage2018(source)
    recent=proxy()[use] if use!='off' else np.zeros_like(z9)
    g=weathering(ground)
    q=prior_joint(floor if model=='C' else 1.,weights)
    # Miss rates of the four operations, with the previously published WFS split kept fixed.
    any0=z9.astype(float) if old=='binary' else d['frac']
    hit0=np.where(t['tow'],.92*(.35+.65*g),.95*(.55+.45*g))
    miss=(1-hit0*any0)*(1-.95*(.60+.40*g)*mask)*(1-.96*.85*(.65+.35*g)*recent)
    if model=='C':
        blocked=.25*(1-g)
        miss=blocked+(1-blocked)*miss
    covered=np.maximum(any0,mask|recent)
    m0=q*miss
    pro=m0/m0.sum()
    post_here=1-(q*(1-covered)).sum()/m0.sum()
    assert np.allclose(pro.sum(),1)
    return pro,miss,covered,m0.sum(),post_here
def areas():
    d=common();t=terrain()
    gj=json.loads((CACHE/'phase1_bathy_150m.geojson').read_bytes())
    geo=sh.geometry.shape(gj['features'][0]['geometry'])
    cover=m.burn(geo)
    valid=np.isfinite(t['slope'])
    rows=[]
    for w in [25,40,60]:
        arc=abs(d['arc'])<=w*1.852
        for band in [0,32,33,34,35,36,37,38]:
            a=arc if not band else arc&(m.Y< -band)&(m.Y> -band-1)
            all0=m.sumkm(a)
            rows.append(dict(width=w,lat=band,total=all0,wfs_fraction=m.sumkm(a&cover)/all0,
                slope_fraction=m.sumkm(a&valid)/all0,depth_fraction=m.sumkm(a&np.isfinite(t['depth']))/all0,
                outside_wfs=m.sumkm(a&valid&~cover),extra_wfs=m.sumkm(a&cover&~valid)))
    h=pd.DataFrame(rows);h.to_csv(HERE/'bathymetry.csv',index=False,float_format='%.8f')
    print(h.query('lat==0').round(4).to_string(index=False))
def tests():
    rows=[];components_out=[];maps={};d=common()
    table=boxes()
    masks={}
    for model in ['B','C']:
        cases=[('base',{}),('local',dict(source='chart_local')),('trace',dict(source='trace')),('chart',dict(source='chart')),
               ('native',dict(source='chart',old='fine')),('flat',dict(source='chart',ground='flat')),
               ('noAIS',dict(source='chart',use='off')),('jan',dict(source='chart',use='previous')),
               ('dec19',dict(source='chart',use='latest')),('circles',dict(source='chart',use='circles_5.5')),
               ('small',dict(source='chart',use='published_3.0')),('large',dict(source='chart',use='published_8.0'))]
        if model=='C':
            cases.extend([('noDrift',dict(source='chart',floor=1.)),
                          ('lessDrift',dict(source='chart',floor=.30)),('onlyPrimary',dict(source='chart',weights=(1.,0.,0.))),
                          ('equal',dict(source='chart',weights=(1.,1.,1.))),('noPrimary',dict(source='chart',weights=(0.,.5,.5))),
                          ('baseNoDrift',dict(floor=1.))])
        for name,kw in cases:
            pro,surv,cv,rem,post=run_model(model,**kw)
            b=pro[limits(table[table.id=='C1'].iloc[0])].sum()
            groups=components(pro,cv)
            r,y=groups[0]
            if name=='base':
                masks[model]=y
                maps[model+'_source']=y
            first=masks[model]
            if name in ['base','trace','chart','noDrift','native','lessDrift']:
                maps[model+'_'+name]=pro.astype('f4')
                maps[model+'_'+name+'_first']=y
            rec=dict(model=model,variant=name,residual=rem,in_mapped=post,initial_mass=pro[first].sum(),initial_covered=cv[first].mean(),
                C1_box=b,top_mass=r['mass'],top_lat=r['lat'],top_lon=r['lon'],top_area=r['area'],top_covered=r['cover'],
                top_overlap=m.sumkm(y&first)/m.sumkm(y|first))
            rows.append(rec)
            for item,z in groups:
                components_out.append(dict(model=model,variant=name,**item,
                    mean_survival=surv[z].mean(),blank_old=m.sumkm((1-d['frac'])*z),
                    on_chart=m.sumkm(principal()[1]&z),chart=m.sumkm(principal()[0]&principal()[1]&z),
                    trace=m.sumkm(d['traced']&z),caption=m.sumkm(d['caption']&z)))
    q=pd.DataFrame(rows);a=pd.DataFrame(components_out)
    q.to_csv(HERE/'models.csv',index=False,float_format='%.9f')
    a.to_csv(HERE/'groups.csv',index=False,float_format='%.9f')
    np.savez_compressed(CACHE/'fields.npz',**maps)
    print(q[(q.model=='C')|q.variant.isin(['base','chart'])].drop(columns=['top_overlap','top_covered']).round(4).to_string(index=False))
if __name__=='__main__':areas();tests()
