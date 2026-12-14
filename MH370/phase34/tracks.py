"""Compare geometric ship-track proxies with historical chart controls. Do not infer acceptance."""
from reports import *
from rasterio.features import rasterize
from rasterio.transform import from_origin
import re, json
RADS=(3.,5.5,8.)
MODES=['circles','adjacent','published','all_speeds','slow4']
@lru_cache()
def raw(j):
    if j<0:
        a=p.ships()
        return a.loc[a.leg==-j,['utc','lon','lat','kts']].copy().reset_index(drop=True)
    data=[]
    for fix in m.load(j).iter('Placemark'):
        pt=fix.find('Point')
        if pt is None:continue
        k=fix.findtext('name')
        dt=pd.Timestamp(k[:16],tz='UTC')
        speed=re.search(r'([\d.]+)\s*kts',k)
        xy=pt.findtext('coordinates').strip().split(',')
        data.append([dt,float(xy[0]),float(xy[1]),float(speed[1]) if speed else float('nan')])
    return pd.DataFrame(data,columns=['utc','lon','lat','kts'])
@lru_cache()
def selected(j,mode,offset=None):
    d=raw(j)
    x=d.lon.to_numpy();y=d.lat.to_numpy()
    i,k=m.at(x,y)
    in_map=(i>=0)&(k>=0)&(i<m.A.shape[0])&(k<m.A.shape[1])
    near=np.zeros(len(d),bool);near[in_map]=abs(common()['arc'][i[in_map],k[in_map]])<=120
    lim=999 if mode=='all_speeds' else (4 if mode=='slow4' else 6.5)
    use=near&(d.kts.isna()|(d.kts<=lim)).to_numpy()
    if offset is not None:
        assert j in (2,3)
        start,end=('2025-03-25','2025-03-29') if j==2 else ('2025-12-31','2026-01-24')
        u=d.utc+pd.Timedelta(hours=offset)
        use&=((u>=pd.Timestamp(start,tz='UTC'))&(u<pd.Timestamp(end,tz='UTC'))).to_numpy()
    q=d[use].copy()
    assert q.utc.is_monotonic_increasing
    return q,int(near.sum())
@lru_cache()
def segments(j,mode,offset=None):
    d=raw(j)
    q,near_count=selected(j,mode,offset)
    x,y=m.metre(q.lon.to_numpy(),q.lat.to_numpy()); xy=np.column_stack((x,y))
    dist=np.r_[0.,np.hypot(np.diff(x),np.diff(y))][:len(q)]
    lag=q.utc.diff().dt.total_seconds().fillna(0).to_numpy()/3600
    steps=np.r_[0,np.diff(q.index)][:len(q)]
    connect=(dist>=1)&(dist<=40000)
    if mode=='circles':connect[:]=False
    if mode=='adjacent':connect&=(steps==1)&(lag<=1.01)
    neg=connect&((steps>1)|(lag>1.01))
    points=sh.points(xy)
    a=points.copy()
    if connect.any():a[connect]=sh.linestrings(np.stack((np.roll(xy,1,axis=0)[connect],xy[connect]),axis=1))
    stats=dict(total=len(d),near=near_count,selected=len(q),gaps=neg.sum(),gap_length=dist[neg].sum()/1e3,
               gap_hours=lag[neg].sum(),longest_hours=lag[connect].max(initial=0),
               segments=connect.sum(),length=dist[connect].sum()/1e3,
               first=str(q.utc.iloc[0]) if len(q) else '',last=str(q.utc.iloc[-1]) if len(q) else '')
    return a,stats
def burn(j,mode,r,offset=None):
    buf=sh.buffer(segments(j,mode,offset)[0],r*1000,quad_segs=8)
    if not len(buf):return np.zeros_like(m.A,bool)
    geo=sh.transform(buf,m.degree,interleaved=False)
    return rasterize(geo,out_shape=m.A.shape,transform=from_origin(85.5,-32,.01,.01),default_value=1,dtype=np.uint8).astype(bool)
def proximity():
    v,xy=compare_pts()
    pts=sh.points(*m.metre(v.x.to_numpy(),v.y.to_numpy()))
    rows=[]
    for j in [-1,-2,-3,-4,1,2,3,4,5]:
        for mode in MODES:
            a,stat=segments(j,mode)
            # Position, path or interpolated chord, not distance to an AUV.
            ds=sh.distance(pts[:,None],a[None,:]).min(axis=1)/1000 if len(a) else np.full(len(v),np.nan)
            rows.append(pd.DataFrame(dict(id=v.id,leg=j,mode=mode,km=ds)))
    d=pd.concat(rows,ignore_index=True)
    d.to_csv(HERE/'point_distance.csv',index=False,float_format='%.7f')
    b=v.copy().set_index('id')
    for group,leg in [('sc',[-1,-2,-3,-4]),('old',[1,2,3]),('dec',[4]),('dec19',[5])]:
        for mode in ('circles','published','adjacent'):
            b[group+'_'+mode]=d[(d.leg.isin(leg))&(d['mode']==mode)].groupby('id').km.min()
    b.to_csv(HERE/'by_target.csv',float_format='%.7f')
    print(b.loc[['B0006','B0025','B0001','chart','2110_chart','Pinho_C','CSIRO','weekB','U2_1','U2_2','P12']].filter(regex='circles|published').round(2).to_string(),flush=True)
def run():
    d=common();f,ins=principal()
    safe=interior(f,ins)
    areas={'full':ins,'south33':ins&(m.Y< -33),'safe33':safe&(m.Y< -33),'old_empty':safe&(m.Y< -33)&(d['frac']<.01)}
    segment_stats=[];compare=[];cases=[];obs={};perleg=[]
    for mode in MODES:
        for j in [-1,-2,-3,-4,1,2,3,4,5]:segment_stats.append(dict(mode=mode,leg=j,**segments(j,mode)[1]))
        for r in RADS:
            masks={j:burn(j,mode,r) for j in [-1,-2,-3,-4,1,2,3,4,5]}
            sc=np.logical_or.reduce([masks[-j] for j in range(1,5)])
            prev=np.logical_or.reduce([masks[j] for j in range(1,4)])
            now=prev|masks[4];latest=prev|masks[5]
            for j,a in masks.items():
                perleg.append(dict(mode=mode,radius=r,leg=j,km2=m.sumkm(a),in_proposal=m.sumkm(a&d['plan'])))
            for key,roi in areas.items():
                compare.append(dict(mode=mode,radius=r,region=key,**test(sc,f,roi)))
            if mode=='published' and r==5.5:
                obs.update(sc=sc,previous=prev,current=now,dec=masks[4],latest=latest,leg1=masks[1],leg2=masks[2],leg3=masks[3])
            if r==5.5 or mode=='published':obs[mode+'_'+str(r)]=now
            for group,proxy in [('jan',prev),('dec',masks[4]),('all',now),('19Z',latest)]:
                for label,zone in [('proposal',d['plan']),('25nm',abs(d['arc'])<=25*1.852),('40nm',abs(d['arc'])<=40*1.852)]:
                    z=zone&proxy
                    q=dict(mode=mode,radius=r,group=group,region=label,km2=m.sumkm(z),increment_dec=m.sumkm(z&~prev))
                    for strategy,pre in [('published',(d['n']>=3)|d['caption']),('trace',d['traced']+(~d['traced'])*d['frac'])]:
                        q[strategy+'_new']=m.sumkm(z*(1-pre.astype(float)))
                        q[strategy+'_remain']=m.sumkm(zone*(~proxy)*(1-pre.astype(float)))
                    cases.append(q)
        print('measured',mode,flush=True)
    np.savez_compressed(CACHE/'ships.npz',**obs)
    for name,recs in [('series',segment_stats),('calibration',compare),('operations',cases),('legs',perleg)]:
        a=pd.DataFrame(recs)
        a.to_csv(HERE/f'{name}.csv',index=False,float_format='%.8f')
        if name=='operations':
            ref=json.loads(m.entries()['results/unblinded_summary.json'])['coverage_accounting']
            for row in a.query("group=='all' and mode=='published'").itertuples():
                source='oi_proposed_2024_area' if row.region=='proposal' else f'corridor_{row.region}_32S_39S'
                rec=next(v for k,v in ref[source]['oi2025_2026_by_radius'].items() if k.startswith('r'+str(row.radius).replace('.','p')))
                for x,key in [(row.km2,'oi2526_total_km2'),(row.published_new,'oi2526_newly_cleared_km2'),(row.published_remain,'still_unsearched_km2')]:
                    assert abs(rec[key]-x)<.051,(source,row.radius,key,x,rec[key])
    s=pd.DataFrame(segment_stats)
    print(s.query("mode=='published'")[['leg','selected','gaps','gap_length','longest_hours']].round(2).to_string(index=False))
    print(pd.DataFrame(compare).query("region=='safe33' and (mode=='published' or radius==5.5)").round(3).to_string(index=False))
    print(pd.DataFrame(cases).query("region=='proposal' and radius==5.5 and mode=='published'").round(2).to_string(index=False))
if __name__=='__main__':proximity();run()
