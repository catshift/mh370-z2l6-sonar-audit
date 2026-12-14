"""Area and signal summary over fixed bands, positions and the published map colours."""
from survey import *
from probe import in_box,mapped,rectangle
@lru_cache()
def grid():
    with np.load(CACHE/'survey.npz') as f:
        assert f['names'].tolist()==NAMES
        v=np.ascontiguousarray(np.moveaxis(f['v'],-1,0))
    r={name:b for name,b in zip(NAMES,v)}
    r.update(terrain())
    r['area']=np.broadcast_to(.01*correction(r['y'])[:,None],r['valid'].shape)
    r['box']=in_box(r['x'][None,:],r['y'][:,None])
    r['plotted'],r['inside']=mapped()
    for dark in ['dark','all32','all64','anydark']:
        r['patch_'+dark]=(r['valid']>=380)&(r[dark]*10>=r['valid']*9)
    r['patch_tow']=(r['Tow_n']>=380)&(r['Tow_lo']*10>=r['Tow_n']*9)
    r['patch_auv']=(r['AUV_n']>=380)&(r['AUV_lo']*10>=r['AUV_n']*9)
    return r
def ratio(a,b):return a/b if b else np.nan
def stats(mask):
    z=grid()
    iy,ix=np.where(mask)
    area=z['area'][iy,ix];km=area.sum()
    if km==0:return dict(km=0)
    w={n:np.sum(area*z[n][iy,ix])/400 for n in NAMES}
    vals=dict(km=km,subcells=len(ix),**w)
    for n,k in [('tow_seen','Tow_n'),('auv_seen','AUV_n'),('dhj_seen','DHJ_n'),('seen','valid'),('overlap','multi')]:
        vals[n+'_pct']=100*ratio(w[k],km)
    for k in LABEL:
        vals[k+'_weak_pct']=100*ratio(w[k+'_lo'],w[k+'_n'])
        vals[k+'_br']=100*ratio(w[k+'_hi'],w[k+'_n'])
    for k in ['all32','all64','dark','anydark','any32','any64','bright']:
        vals[k+'_pct']=100*ratio(w[k],w['valid'])
    vals['other_pct']=100*ratio(w['tow_low_other'],w['Tow_lo'])
    vals['other_overlap_pct']=100*ratio(w['tow_low_other'],w['tow_low_multi'])
    vals['rescue_pct']=100*ratio(w['anydark']-w['dark'],w['anydark'])
    for k in ('patch_dark','patch_all32','patch_all64','patch_tow','patch_auv','patch_anydark'):
        vals[k]=int(z[k][iy,ix].sum())
    for k in ['depth','mb','slope_native','slope_smooth','plotted']:
        q=z[k][iy,ix];q=q[np.isfinite(q)]
        vals[k+'_frac']=len(q)/len(ix)
        if len(q):
            vals[k+'_q10'],vals[k+'_q50'],vals[k+'_q90']=np.percentile(q,[10,50,90])
            vals[k+'_mean']=q.mean(dtype='float64')
            vals[k+'_max']=q.max()
            if k=='depth':vals['relief']=np.ptp(q)
            if 'slope' in k:vals[k+'_steep']=100*np.mean(q>=10)
    return vals
def subsets():
    z=grid();box=z['box']
    yield 'all',np.ones_like(box)
    yield 'box',box
    yield 'map',z['inside']
    yield 'map_other',z['inside']&~box
    yield 'box_out',~box
    for area,sub in [('box',box),('other',~box)]:
        for tag,m in [('native',z['slope_native']),('smooth',z['slope_smooth'])]:
            for lo,hi in [(0,2),(2,5),(5,10),(10,15),(15,90)]:
                yield f'{area}_{tag}_{lo}',sub&(m>=lo)&(m<hi)
        yield area+'_steep',sub&(z['slope_native']>=10)
        yield area+'_steep_m',sub&(z['slope_native']>=10)&(z['multi']>=380)
        yield area+'_steep_s',sub&(z['slope_native']>=10)&(z['multi']<=20)
        yield area+'_all',sub&(z['valid']>=380)
        for lo,hi in [(0,.1),(.1,.4),(.4,.7),(.7,.9),(.9,1.01)]:
            yield f'{area}_rel_{lo}',sub&(z['plotted']>=lo)&(z['plotted']<hi)
def places():
    z=grid()
    for name,x,y in load_sites():
        a,b=data.scales(y)
        d=np.hypot((z['x']-x)*a,(z['y'][:,None]-y)*b)
        for r in [1000,2000,5000]:yield name,r,d<=r
def main():
    z=grid()
    v=pd.DataFrame([dict(group=tag,**stats(q)) for tag,q in subsets()])
    v.to_csv(HERE/'regions.csv',index=False,float_format='%.8f')
    p=pd.DataFrame([dict(label=tag,radius=r,**stats(q)) for tag,r,q in places()])
    p.to_csv(HERE/'nearby.csv',index=False,float_format='%.8f')
    columns=['km','seen_pct','overlap_pct','Tow_weak_pct','AUV_weak_pct','dark_pct','other_pct','patch_tow','patch_dark','slope_native_steep']
    print(v.loc[v.group.isin(['box','box_steep','other_steep','box_native_0','box_native_15','other_native_0','other_native_15','box_rel_0.7','box_rel_0.9']),['group']+columns].round(3).to_string(index=False))
    print(p[(p.radius==2000)][['label','relief']+columns[1:]].round(2).to_string(index=False))
    print('box',rectangle())
if __name__=='__main__':main()
