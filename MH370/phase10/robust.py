"""Inside ±25 NM: common residual after footprint union, labelled against the GA mask."""
from relate import *
from core import clipped
from native_check import gd,tiles,ExitStack
def combo():
    return sh.union_all([cov('OI18'),o.shape('filled'),*[o.shape('blue',k) for k in o.models2()]])
def segment(m,p,rule):
    r,total,inside=clipped(m,p)
    assert p.difference(footprint()).area==0.
    ids,n=st.label(r,rule)
    size=np.bincount(ids,weights=(r[:,2]-r[:,1]+1)*m.area[r[:,0]])
    assert np.count_nonzero(size)==n and abs(total-size.sum())<.00001
    # A 25 m full disk requires far more than 0.0007 km² in the 5 m sample grid.
    t=np.flatnonzero(size>=.0007)
    order=np.argsort(ids,kind='stable')
    cuts=np.searchsorted(ids[order],np.arange(len(size)+1))
    pieces={}
    records=[]
    for k in t:
        group=r[order[cuts[k]:cuts[k+1]]]
        pieces[k]=group
        records.append(dict(k=k,km2=size[k],**st.describe(group,m.x,m.y)))
    q=pd.DataFrame(records).sort_values('rad_m',ascending=False).reset_index(drop=True)
    q['s'],q['r']=arc.offset(q.x.values,q.y.values)
    q['edge_m']=sh.distance(sh.points(*base.xy(q.x.values,q.y.values)),p.boundary)*1000.
    info=dict(area=total,inside=inside,expected=p.area,n=n,max_km2=size.max(),max_rad_m=q.rad_m.max(),
        n25=(q.rad_m>=25.).sum(),n50=(q.rad_m>=50.).sum(),n100=(q.rad_m>=100.).sum(),
        core50_km2=q.core_50m_km2.sum(),core100_km2=q.core_100m_km2.sum())
    return q,info,pieces
def attach(q):
    ref=st.table()
    q=q.copy()
    for j,row in q.iterrows():
        a=ref[(ref.south<=row.y)&(ref.north>=row.y)&(ref.west<=row.x)&(ref.east>=row.x)]
        if len(a):
            i=np.argmin(np.hypot(a.x-row.x,a.y-row.y))
            q.loc[j,'full_id']=a.iloc[i].id
            q.loc[j,'full_km2']=a.iloc[i].km2
    return q
def verify(q,m,pieces):
    q=attach(q)
    q['id']=['M%03d'%(i+1) for i in range(len(q))]
    q.to_csv(ROOT/'residual25.csv',index=False,float_format='%.8f')
    q=q.query('rad_m>=50').copy()
    assert q.id.is_unique
    details=[];ff=[]
    with gd.rio.Env(GDAL_CACHEMAX=300000000),ExitStack() as stack:
        raw=gd.opens(stack)
        bathy=gd.phase1(stack)
        for p in q.itertuples():
            geo=gd.order_polygon(gd.shape_of(pieces[p.k],m.x,m.y))
            g=sh.transform(geo,base.xy,interleaved=False)
            assert abs(g.area/p.km2-1.)<.0001
            rec=dict(id=p.id,dist18=g.distance(cov('OI18')),distSlide=g.distance(o.shape()),
                     distShip25=g.distance(cov('ship25')),distDec=g.distance(sh.multipoints(positions(dec()))))
            rec.update(gd.environment(bathy,p.x,p.y));rec.update(gd.local_masks(raw,p))
            details.append(rec)
            meta={k:getattr(p,k) for k in ['id','km2','rad_m','s','r','x','y']}
            meta.update(kind='public mosaic gap after schematic 2018 buffer only',
                    credit='Governments of Australia, Malaysia and the People’s Republic of China (2018). Derived mask. CC BY 4.0')
            ff.append(dict(type='Feature',properties=meta,geometry=gd.mapping(geo)))
    (ROOT/'residual25.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=ff),ensure_ascii=False,separators=(',',':')),encoding='utf8')
    out=q.merge(pd.DataFrame(details),on='id',validate='one_to_one')
    out.to_csv(CACHE/'before_web.csv',index=False)
    out=out.merge(tiles(q),on='id',validate='one_to_one')
    out.to_csv(ROOT/'verified25.csv',index=False,float_format='%.8f')
    print(out[['id','full_id','km2','x','y','s','r','rad_m','native_clear_m','depth_m','slope_p90','web_total','web_on']].round(3).head(12).to_string(index=False),flush=True)
def main():
    main=band(*FOCUS,-25,25)
    obj=combo()
    summary=[]
    for ph in range(3):
        m=st.Measure(ph)
        runs=[(2.,True)] if ph else [(2.,True),(2.,False),(3.,True),(5.,True)]
        for radius,rule in runs:
            p=main.difference(obj.buffer(radius))
            q,meta,pieces=segment(m,p,rule)
            summary.append(dict(phase=ph,km=radius,rule=8 if rule else 4,**meta))
            print(ph,radius,rule,meta['n'],meta['n50'],meta['n100'],round(meta['area'],5),flush=True)
            if ph==0 and radius==2. and rule:verify(q,m,pieces)
    pd.DataFrame(summary).to_csv(ROOT/'robust25.csv',index=False,float_format='%.8f')
if __name__=='__main__':main()
