"""Expand support with no gaps. Contrast a fixed original affine and geographic alternatives."""
from extend import *
from ranking import *
def frame75(n,scheme,src):
    x,y,h,shift=join(n)
    X,Y,Z=grid72(n)
    assert np.max(abs(x[shift:shift+len(X)]-X))<1.e-8
    x[shift:shift+len(X)]=X # avoid floor ties at exact Web Mercator pixel boundaries
    if scheme!='original':
        dx=(X[-1]-X[0])/len(X)
        loc={'west':0.,'middle':.5,'east':1.}[scheme]
        x=X[0]+(np.arange(len(x))-shift+loc)*dx
    m=aggregate(src,edges(x),edges(y))
    u,v=px(x,y)
    a=dict(cov=composite(u,v),alt=composite(u,v,'alpha'))
    folder=C75/scheme;folder.mkdir(exist_ok=True)
    t=make(n,(x,y,h,a,m),folder)
    j=t['j'];i=t['i']
    extra=(i<shift)|(i>=shift+len(X))
    y0=audit['band_coverage_stats'][n]['corridor_area_km2']
    prior=data(n)
    if scheme=='original':
        for key0 in ('lat','lon','coarse','alpha','cap','fine','traced','z','key','j','d'):
            assert np.array_equal(t[key0][~extra],prior[key0]),key0
        same=(i!=shift)&(i!=shift+len(X)-1)
        delta=abs(t['s'][~extra]-prior['s'])
        assert delta[same[~extra]].max()<1.e-4
        change=int((delta>1.e-4).sum())
    else:change=-1
    g,_=summarise(n,t,{'extra':extra.astype(float)})
    return g,dict(band=n,scheme=scheme,original=y0,pixels=len(i),added=t['area'][extra].sum(),new_tiled=float(t['area'].sum()),
        kept=g.area.sum(),added_kept=g.area@g.extra,changed_edge=change)
def build(schemes):
    src=mesh(0,False)
    out=[]
    for scheme in schemes:
        rows=[]
        for n in NAMES:
            g,stat=frame75(n,scheme,src)
            rows.append(g)
            out.append(stat)
        g=pd.concat(rows,ignore_index=True)
        g.to_csv(P75/('grid_'+scheme+'.csv.gz'),index=False,float_format='%.11f',compression={'method':'gzip','mtime':0})
        print('completed',scheme,len(g),g.area.sum(),g.area@g.extra,flush=True)
        pd.DataFrame(out).to_csv(P75/'harvest.csv',index=False,float_format='%.8f')
def evaluate(schemes):
    rows=[];hot=[]
    v=pd.read_csv(P74/'ten.csv')
    old=df74()
    for name in ['cut']+schemes:
        if name=='cut':g=old.assign(extra=0.)
        else:g=pd.read_csv(P75/('grid_'+name+'.csv.gz'))
        vals,modes=ingredients(g)
        fixed=np.array([np.flatnonzero((g.band==r.band)&(g.key==r.key))[0] for r in v.itertuples()])
        master=neighbors(g,fixed)
        for field in ['caption_coarse','chart_coarse','chart_fine','trace_fine','fine_flat','fine_dep','fine_ship0','fine_ship3','fine_ship8','caption_flat']:
            for label,w in [('published',W),('equal',np.ones(3)/3),('evidence',softmax(loge('smc')))]:
                f=normalize(weight(g,vals,field,['bto'])*(w@modes))
                best=selected(g,f);b=readout(g,f,best)
                near=neighbors(g,best,15.)[:,fixed]
                orig=normalize(weight(old,ingredients(old)[0],field,['bto'])*(w@ingredients(old)[1]))
                oldbest=selected(old,orig)
                hot.append(b[['band','key','rank','lat','lon','d','score','box_weight','extra','area','maxs','slope','fine','caption','trace','chart','ins','boat']].assign(grid=name,field=field,mode=label))
                rows.append(dict(grid=name,field=field,mode=label,n=len(g),A=g.area.sum(),x=b.lon.iloc[0],y=b.lat.iloc[0],
                    south37=f[(g.lat>=-38)&(g.lat< -37)].sum(),south34=f[(g.lat>=-35)&(g.lat< -34)].sum(),
                    mean=f@g.lat,new_mass=f@g.extra,only_extra=f[g.extra>.999].sum(),max_extra=f[g.extra>.99].max(initial=0.),
                    near_fixed=near.any(axis=0).sum(),same=len(set(best)&set(fixed)),
                    from_cut=len(set(zip(old.band[oldbest],old.key[oldbest]))&set(zip(b.band,b.key))),
                    new_10=(g.extra[best]>.50).sum(),first_new_rank=1+sum(f>f[g.extra>.99].max(initial=0.)) if name!='cut' else 0,
                    published_mass=f[master.any(axis=0)].sum(),new_10_mass=f[neighbors(g,best).any(axis=0)].sum()))
    a=pd.DataFrame(rows)
    a.to_csv(P75/'sensitivity.csv',index=False,float_format='%.10f')
    pd.concat(hot).to_csv(P75/'tops.csv.gz',index=False,float_format='%.10f',compression={'method':'gzip','mtime':0})
    print(a.query("field in ['caption_coarse','chart_fine'] & mode=='published'")[['grid','field','x','y','mean','new_mass','new_10','first_new_rank','from_cut','published_mass']].round(5).to_string(index=False))
if __name__=='__main__':
    schemes=['original','west','middle','east']
    if 'check' not in sys.argv:build(schemes)
    evaluate(schemes)
