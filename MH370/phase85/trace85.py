"""Axis from pre-existing plan maps, adjacent-line station check, and archive crosswalk."""
from local85 import *
from scipy.interpolate import PchipInterpolator,CubicSpline
from pyproj import Geod
def heads():
    b=pd.read_csv(P/'headers.csv',dtype={'hhmm':str})
    x=pd.read_csv(R/'phase32'/'registry.csv')
    b['primary']=b.gp.map(lambda i:f'GP-{i:03d}')
    z=b.merge(x[['primary','file','modified']],on='primary',how='left')
    assert z.file.notna().all() and len(z)==len(b)==45
    d=pd.read_csv(R/'phase32'/'crosswalk.csv')
    d=d[d.ref.str.startswith('GP-')].copy()
    d['primary']=d.ref.str[:6]
    z=z.merge(d[['primary','lon','lat']],how='left')
    x,y=z.x.to_numpy(),z.y.to_numpy()
    z['arcgis_m']=Geod(ellps='WGS84').inv(x,y,z.lon.to_numpy(),z.lat.to_numpy())[2]
    z['s'],z['c']=sc(x,y)
    z['residual_m']=1000*(z.c-4.91921-.003938*z.s)
    z.to_csv(P/'reports.csv',index=False,float_format='%.8f')
    print(z.arcgis_m.dropna())
    t=z.merge(pd.read_csv(P/'chain.csv'),on='gp')
    t['origin']=np.where(t.end=='N',t.s+t.km,t.s-t.km)
    t['line_no']=t.line.str.extract('([0-9]+)').astype(int)
    t['family']=np.where(t.line_no%2,'odd','even')
    t['delta_loo']=[v.origin-t.loc[(v.end==t.end)&(t.line_no!=v.line_no),'origin'].median() for v in t.itertuples()]
    print(t.groupby('end').origin.describe())
    t.to_csv(P/'chaincheck.csv',index=False,float_format='%.8f')
    return t,z
def run():
    t,z=heads()
    d=labels2()
    a=d.query('line==6').copy()
    a['seg']=np.floor(a.s*2)/2
    b=a.groupby('seg').agg({'s':'mean','c':'median'}).reset_index(drop=True)
    p=pd.read_csv(P/'local.csv')
    g=pd.concat([b.assign(page=2),p[['page','s','c']]]).sort_values('s')
    g.to_csv(P/'plan.csv',index=False,float_format='%.8f')
    v=pd.read_csv(R/'phase82'/'held.csv').query('limit==.03').copy()
    v['red_count']=[(abs(a.s-r.s)<.25).sum() for r in v.itertuples()]
    for l in [4,6,8]:
        w=d[d.line==l]
        v[f'L{l}_m']=[(w.c[abs(w.s-r.s)<.25].median()-r.c)*1.e3 for r in v.itertuples()]
    for k,model in [('linear',lambda s:np.interp(s,g.s,g.c)),('pchip',PchipInterpolator(g.s,g.c)),
                   ('broad',lambda s:np.interp(s,[p[p.page==66].s.iloc[0],b.s.iloc[0]],[p[p.page==66].c.iloc[0],b.c.iloc[0]]))]:
        v[k+'_m']=(model(v.s)-v.c)*1000
    v[['a','b','block','x','y','s','c','red_count','L4_m','L6_m','L8_m','linear_m','pchip_m','broad_m']].to_csv(P/'distances.csv',index=False,float_format='%.8f')
    print(v[['block','s','red_count','L4_m','L6_m','L8_m','linear_m','pchip_m']].round(2).to_string(index=False))
    north=t[t.end=='N'].origin.median()
    h=pd.read_csv(R/'phase82'/'panels.csv').query('limit==.03').copy()
    h=h[['block','x','y','s','c','km2']]
    h['fromN']=north-h.s
    h['fromN_even']=t[(t.end=='N')&(t.family=='even')].origin.median()-h.s
    h['fromS']=h.s-t[t.end=='S'].origin.median()
    h['before031']=h.s-float(z[z.gp==31].s.iloc[0])
    h['from030']=float(z[z.gp==30].s.iloc[0])-h.s
    h['ne_map']=h.block>=4
    h.to_csv(P/'lookup.csv',index=False,float_format='%.7f')
    print(h.round(2).to_string(index=False))
if __name__=='__main__':run()
