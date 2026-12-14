"""Use terrain and candidate map marks to challenge the grey-edge fit.
Compare alternate digitizations. Areas are schematic map areas, not sonar exclusion.
"""
from register import *
from regions import cov,band,points,sites,footprint
from shapely.geometry import mapping
KNOWN=np.array([IG,(92.6,-34.7),(91.8,-35.3),(92.8,-35.6)])
# Red diamond is the held-out UGIB point. Unnamed orange circles are tested as CSIRO markers.
def marks():
    obs=[]
    for i,(key,(x,y)) in enumerate(list(MARKERS.items())[:4]):
        x=int(x);y=int(y)
        box=photo()[y-10:y+11,x-10:x+11]
        d=np.linalg.norm(box-([225,24,28] if i==0 else [250,127,10]),axis=2)
        obs.append(np.argwhere(d<82).mean(0)[::-1]-10+[x,y])
    return np.array(obs)
@lru_cache(None)
def models2():
    w,s=use()
    xy=points(*KNOWN.T)
    m=marks()
    delta=m-map_to_px(xy,w,s)
    def shifted(dx):return (w+np.r_[dx,0.,0.],s)
    def refit(sl):
        q=xy_to_proj(xy,s)
        return least_squares(lambda w:(q[sl]@mat(w).T+w[:2]-m[sl]).ravel(),w).x,s
    return dict(edge=(w,s),terrain=shifted([5.,-5.]),etopo1=shifted([5.,-3.]),
        three=shifted(delta[1:].mean(0)),threeFull=refit(slice(1,None)),
        ig=shifted(delta[0]),fourFull=refit(slice(None)))
def diagnose():
    c=controls();a=surface(.75)
    y=[];ds=[]
    for k,(w,s) in models2().items():
        d=cKDTree(map_to_px(a,w,s)).query(c)[0]
        dd=np.linalg.norm(marks()-map_to_px(points(*KNOWN.T),w,s),axis=1)
        u,v=base.ll(*px_to_map(blue_dashes(),w,s).T)
        arc_s,r=arc.offset(u,v)
        out=dict(model=k,x=w[0],y=w[1],scale=np.linalg.norm(w[2:]),deg=np.rad2deg(np.arctan2(*w[2:][::-1])),
                 med=np.median(d),p95=np.quantile(d,.95),ig=dd[0],nw=dd[1],sw=dd[2],se=dd[3],arc=np.median(r),arc_sd=r.std())
        ds.append(out)
        obs=np.array(list(MARKERS.values()))
        obs[:4]=marks()
        ll=base.ll(*px_to_map(obs,w,s).T)
        for nm,(x,y0),(u,v,t,g) in zip(MARKERS,obs,np.column_stack([*ll,*arc.offset(*ll)])):
            y.append(dict(model=k,name=nm,x=x,y=y0,lon=u,lat=v,s=t,r=g,vs_dashes=g-out['arc']))
    pd.DataFrame(y).to_csv(ROOT/'marks.csv',index=False,float_format='%.6f')
    stats=pd.DataFrame(ds)
    stats.to_csv(ROOT/'controls.csv',index=False,float_format='%.7f')
    print(stats.round(3).to_string(index=False))
# Order follows the dark strokes. Manual interpolation within the IG label at x~520.
BLUE=np.array([(218,469),(395,308),(403,307),(513,200),(640,68),(703,0),(826,0),(800,29),
  (814,42),(719,146),(681,186),(584,286),(477,390),(479,393),(401,467),(299,557),
  (293,557),(288,553),(277,551),(284,544),(284,541),(454,383),(450,378),(455,365),
  (462,363),(479,347),(472,339),(481,340),(493,335),(581,250),(661,169),(635,141),
  (542,235),(536,243),(532,242),(515,259),(514,265),(510,262),(486,282),(431,335),
  (426,334),(393,366),(382,356),(377,361),(374,357),(341,388),(344,393),(331,406),
  (326,402),(233,485)],float)
# Intermediate points read near local maximum of red minus blue across the borders.
ORANGE={'NW':[(280,379),(341,322),(383,283),(423,245),(484,186),(503,205),(404,305),(296,396)],
        'SE':[(375,490),(478,394),(478,390),(583,287),(604,307),(542,371),(500,412),(459,454),(397,514)]}
@lru_cache(None)
def segmented():
    _,b,_=masks()
    n,l,size,_=cv2.connectedComponentsWithStats(b.astype('u1'))
    bi=np.isin(l,np.where((size[:,4]>500)&(np.arange(n)>0))[0]).astype('u1')
    # Connect exposed fill at the label, replace orange markers, then close and fill.
    cv2.line(bi,(536,296),(507,323),1,7)
    cv2.line(bi,(559,298),(533,323),1,7)
    for x,y in [(291,425),(364,357),(383,460)]:cv2.circle(bi,(x,y),6,1,-1)
    m,p=main_shape(bi,4)
    assert not np.any(bi&~(m>0))
    return np.asarray(sh.Polygon(p).buffer(1.5).simplify(.65).exterior.coords)
@lru_cache(None)
def shape(key='blue',model='terrain'):
    w,s=models2()[model]
    if key in ORANGE:a=ORANGE[key]
    elif key=='blue':a=BLUE
    elif key=='filled':a=segmented()
    elif key in ['slashA','slashB']:
        return sh.LineString(px_to_map(np.array([MARKERS[key+str(i)] for i in range(2)]),w,s))
    else:raise KeyError(key)
    b=sh.Polygon(a)
    assert b.is_valid,sh.is_valid_reason(b)
    p=sh.Polygon(px_to_map(np.array(sh.segmentize(b,1.5).exterior.coords),w,s))
    assert p.is_valid
    return p
def features():
    ff=[]
    for k in ['blue','filled','NW','SE','slashA','slashB']:
        g=shape(k)
        d=dict(name=k,source='2024 briefing figure, approximate only',units='km',
               kind='symbol only' if k.startswith('slash') else 'proposed' if k in ORANGE else 'historical diagram')
        p=sh.transform(g,base.ll,interleaved=False)
        ff.append(dict(type='Feature',properties=d,geometry=mapping(p)))
    (ROOT/'diagram.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=ff),separators=(',',':'))+'\n',encoding='utf8')
def bare(m,g):
    if g.is_empty:return 0.
    seen,inside=m.calc(g)
    outside=0. if footprint().covers(g) else g.difference(footprint()).area
    return max(0.,inside-seen)+outside
def overlaps():
    m=st.Measure(0)
    areas=[]
    src=cov('OI18')
    for name in ['blue','filled','NW','SE']:
        for model in models2():
            geom=shape(name,model)
            # Ignore cropped map edges and the NE above the priority latitude.
            p=geom.intersection(band(33.,37.,-62,62))
            y=p.intersection(src)
            areas.append(dict(map=name,model=model,full=geom.area,local_area=p.area,
                        old_overlap=p.area-bare(m,p),traced_overlap=y.area,
                        unique=bare(m,p.difference(src)),beyond2=bare(m,p.difference(src.buffer(2.))),
                        beyond3=bare(m,p.difference(src.buffer(3.)))))
    d=pd.DataFrame(areas)
    d.to_csv(ROOT/'diagram_compare.csv',index=False,float_format='%.5f')
    print(d.query('model=="terrain"').round(2).to_string(index=False),flush=True)
    bands={'near':band(35.25,37.,-15,15),'mid':band(35.25,37.,-25,25),'wide':band(35.25,37.,-45,45),
           'seamNW':band(34.72,34.98,-32.,0.),'seamSE':band(34.72,34.98,0.,32.),
           'slash':band(34.65,34.90,-32.,-12.),'inner':band(33.,36.,-15.,15.)}
    out=[]
    for name,b in bands.items():
        old=bare(m,b)
        for key,model in [('traced','week'),('filled','terrain')]+[('blue',x) for x in models2()]:
            g=src if key=='traced' else shape(key,model)
            vals=dict(sector=name,key=key,model=model,area=b.area,old_blank=old)
            for shift in [-3,-2,-1,0,1,2,3]:
                if key=='blue' and model not in ['terrain','edge','three'] and shift:continue
                c=b.difference(g.buffer(shift) if shift else g)
                vals['gap_'+str(shift)]=bare(m,c)
            out.append(vals)
        print(name,round(old,2),[round(v['gap_0'],1) for v in out if v['sector']==name],flush=True)
    pd.DataFrame(out).to_csv(ROOT/'comparisons.csv',index=False,float_format='%.6f')
if __name__=='__main__':
    diagnose()
    features()
    overlaps()
