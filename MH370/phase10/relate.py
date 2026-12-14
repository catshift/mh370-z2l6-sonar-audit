"""Cross-read the diagram and public ship fixes. No inferred acoustic footprints."""
from streams import *
sys.path.insert(0,str(ROOT.parent/'phase12'))
import overlay as o
def geometries():
    return {'2018_week':cov('OI18'),'2018_box':alt('oi2018'),'2024_blue':o.shape(),
        '2024_NW':o.shape('NW'),'2024_SE':o.shape('SE'),'2024_fill':o.shape('filled'),
        '2024_edgeNW':o.shape('NW','edge'),'2024_marksNW':o.shape('NW','three'),
        '2024_marksSE':o.shape('SE','three'),'2024_edgeSE':o.shape('SE','edge'),
        'CAPTION_NW':capline(7),'CAPTION_SE':capline(6),'CAPTION_2018':capline(5),
        'web_reconstruction':alt('oi2025'),'web_remainder':alt('simple-left'),
        '2025_approx':cov('ship25'),'2025_web':alt('ops'),'slashA':o.shape('slashA'),'slashB':o.shape('slashB')}
def distribute():
    rows=[]
    for name,key in [('NW',7),('SE',6),('blue',5)]:
        a=capline(key)
        p=sh.points(np.array(sh.segmentize(a,.5).coords))
        if key==5:
            lon,lat=base.ll(sh.get_x(p),sh.get_y(p))
            s,r=arc.offset(lon,lat)
            p=p[(s>=33.)&(s<=36.5)]
        for model in o.models2():
            g=o.shape(name,model)
            d=sh.distance(p,g.boundary)
            rows.append(dict(line=name,model=model,n=len(p),mean=d.mean(),min=d.min(),p05=np.quantile(d,.05),median=np.median(d),
                             p95=np.quantile(d,.95),max=d.max()))
    pd.DataFrame(rows).to_csv(ROOT/'caplines.csv',index=False,float_format='%.6f')
def blocks():
    a=dec()
    before=ships()
    for k in (1,2,3):
        yield 'leg'+str(k),before.query("leg==@k and inbox and kts<4")
    yield 'dec',a
    yield 'decslow',a.query('kts<4')
    yield 'dec8to12',a[a.utc.dt.day>=8]
    yield 'dec9to12',a[a.utc.dt.day>=9]
    for d,b in a.groupby(a.utc.dt.day):
        yield f'day{d}',b
def positions(d):return sh.points(*base.xy(d.lon.values,d.lat.values))
def relations():
    objs=geometries()
    rows=[];candidate=[]
    for block,a in blocks():
        p=positions(a)
        for name,obj in objs.items():
            d=sh.distance(p,obj)
            direct=sh.distance(p,obj.boundary) if 'Polygon' in obj.geom_type else np.full_like(d,np.nan)
            rows.append(dict(block=block,layer=name,n=len(p),n_in=(d==0.).sum(),within2=(d<=2.).sum(),within5=(d<=5.).sum(),
                    inside2=((direct>=2.)&(d==0.)).sum(),min=d.min(),median=np.median(d),p90=np.quantile(d,.9),max=d.max()))
        single=sh.multipoints(p)
        select=sites()
        targets={s.site:(s.lon,s.lat) for s in select.itertuples()}
        q=pd.read_csv(ROOT/'gap_top.csv')
        focus=q.query('rad_m>=25 and phase==0 and rule==8 and ft==-1 and w==15')
        assert len(focus)==15 and focus.k.is_unique
        for t in focus.itertuples():targets['core_'+str(t.k)]=(t.x,t.y)
        for k,(x,y) in targets.items():
            g=sh.Point(*base.xy(x,y))
            candidate.append(dict(block=block,site=k,lon=x,lat=y,min_km=g.distance(single)))
    d=pd.DataFrame(rows);y=pd.DataFrame(candidate)
    d.to_csv(ROOT/'track_compare.csv',index=False,float_format='%.5f')
    y.to_csv(ROOT/'proximity.csv',index=False,float_format='%.6f')
    print(d.query("block=='dec8to12'")[['layer','n_in','min','median','max']].round(1).to_string(index=False))
    print(d[d.layer.isin(['2024_NW','2024_SE'])].pivot(index='block',columns='layer',values='n_in').to_string())
    print(y.query("block=='dec'").nsmallest(6,'min_km').round(2).to_string(index=False))
def inter():
    m=st.Measure(0)
    rows=[]
    a=cov('OI18')
    y=alt('oi2018')
    b=o.shape()
    for k,p in [('near',band(35.25,37.,-15,15)),('mid',band(35.25,37.,-25,25)),
                ('wide',band(35.25,37.,-45,45)),('NWedge',band(35.85,36.15,-45,-25)),
                ('NW15',band(35.85,36.15,-25,-15)),('study',band(33.,36.,-25,25))]:
        vals=dict(sector=k,area=p.area,early=o.bare(m,p))
        for key,g in [('week',a),('box',y),('blue',b),('either',a.union(b)),('both',a.intersection(b))]:
            t=p.difference(g)
            vals[key]=o.bare(m,t)
        for sz in [1,2,3,5]:
            plausible=sh.union_all([a,o.shape('filled'),*[o.shape('blue',model) for model in o.models2()]])
            t=p.difference(plausible.buffer(sz))
            vals[f'outside{sz}']=o.bare(m,t)
        rows.append(vals)
    d=pd.DataFrame(rows)
    d.to_csv(ROOT/'unions.csv',index=False,float_format='%.6f')
    print(d.round(2).to_string(index=False))
if __name__=='__main__':
    distribute()
    relations()
    inter()
