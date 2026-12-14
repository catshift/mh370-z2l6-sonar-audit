"""Intersect Site 2 map footprints with two distinct constructions of the priority squares."""
from site107 import *
from rasterio.features import shapes
from affine import Affine
from shapely.ops import nearest_points
def forward(h):
    s,d=h.s_along_nm,h.d_cross_nm
    a=np.linspace(-5,5,501)
    b=np.full_like(a,5.)
    x,y=coords(s+np.r_[a,b,-a,-b],d+np.r_[-b,a,b,-a])
    return sh.Polygon(xy(x,y)).buffer(0)
def inverse(h,km):
    e,f=xy(h.center_lon,h.center_lat)[0]
    v=np.arange(-int(16/km),int(16/km)+1)*km
    m=Affine(km,0,e+v[0]-km/2,0,-km,f+v[-1]+km/2)
    E,F=np.meshgrid(e+v,f-v)
    x,y=ll(np.c_[E.ravel(),F.ravel()])
    s,d=toSD(x,y)
    inside=((abs(s-h.s_along_nm)<5)&(abs(d-h.d_cross_nm)<5)).reshape(E.shape)
    assert not (inside[[0,-1]].any() or inside[:,[0,-1]].any())
    return sh.union_all([sh.geometry.shape(g) for g,v in shapes(inside.astype('u1'),mask=inside,transform=m) if v==1])
def write(regions):
    a=[]
    for k,t in regions.items():
        geom=sh.transform(t,lambda u:np.column_stack(ll(u)))
        assert geom.is_valid
        a.append(dict(type='Feature',properties=dict(id=k,km2=t.area),geometry=sh.geometry.mapping(geom)))
    (P/'outlines.geojson').write_text(ar.json.dumps(dict(type='FeatureCollection',features=a),separators=(',',':'))+'\n')
def run():
    variants=boxes();v=trace();variants[0,'traced','traced',-1,'traced']=v
    main={f'U{n}':variants[n,'aeqd','auto',-1,'edge'] for n in (11,18)}
    main['trace']=v
    a,b=main['U11'],main['U18']
    for k,w in main.items():print(k,w.area,w.hausdorff_distance(b),w.intersection(b).area/w.union(b).area)
    s=old.rep.p.ships()
    z=sh.points(xy(s.lon.values,s.lat.values))
    rows=[];paths=[];corners=[];chosen={}
    for h in targets.iloc[1:3].itertuples():
        tag='SQ%02d'%h.rank
        center=sh.Point(*xy(h.center_lon,h.center_lat)[0])
        for mode in ['forward','100m','50m']:
            reg=forward(h) if mode=='forward' else inverse(h,{'100m':.1,'50m':.05}[mode])
            chosen[tag+'_'+mode]=reg
            near=sh.distance(z,reg)
            for label,use in [('all',np.ones(len(s),bool)),('slow',s.kts<5.),('spring',(s.kts<5.)&(s.utc>='2018-04-01')&(s.utc<'2018-04-18'))]:
                i=np.argmin(np.where(use,near,np.inf))
                paths.append(dict(tag=tag,mode=mode,sample=label,gap=near[i],kts=s.kts.iloc[i],utc=str(s.utc.iloc[i]),
                       n=int(use.sum()),inside=np.sum(use&(near==0)),near3=np.sum(use&(near<3)),near55=np.sum(use&(near<5.5))))
            for (n,proj,read,omit,method),p in variants.items():
                r=dict(tag=tag,mode=mode,week=n,proj=proj,read=read,omit=omit,method=method,area=reg.area,
                       center=center.distance(p),gap=reg.distance(p),common=reg.intersection(p).area)
                if omit==-1 and proj in ['aeqd','traced'] and read!='hand' and method!='hand':
                    for radius in [1,3,5,10,15]:
                        r['within'+str(radius)]=reg.intersection(p.buffer(radius)).area
                    u,w=nearest_points(reg,p)
                    (x1,x2),(y1,y2)=ll(np.array([[u.x,u.y],[w.x,w.y]]))
                    corners.append(dict(tag=tag,mode=mode,week=n,x_square=x1,y_square=y1,x_map=x2,y_map=y2))
                rows.append(r)
    df=pd.DataFrame(rows)
    df.to_csv(P/'tests.csv.gz',index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    pd.DataFrame(corners).to_csv(P/'near.csv',index=False,float_format='%.10g')
    z=pd.DataFrame(paths);z.to_csv(P/'boats.csv',index=False,float_format='%.10g')
    print(df[df.within1.notna()][['tag','mode','week','area','center','gap','common','within1','within3','within5']].round(4).to_string(index=False))
    print(df[df.week!=0].groupby(['tag','mode','week']).agg(lo=('gap','min'),hi=('gap','max'),over=('common','max')).round(4))
    print(z[z['mode']=='50m'].round(2).to_string(index=False))
    write({**main,**chosen})
    controls=pd.read_csv(ROOT/'phase15'/'geological.csv').query('baseline and n>=11').copy()
    points=sh.points(xy(controls.lon.values,controls.lat.values))
    for lab,r in {**main,**chosen}.items():
        controls[lab]=sh.distance(points,r.boundary)*np.where(sh.contains(r,points),-1.,1.)
    export=controls[['tag','lon','lat','reported','day_near']+list(main)+list(chosen)]
    export.to_csv(P/'controls.csv',index=False,float_format='%.10g')
    print(export.round(3).to_string(index=False))
if __name__=='__main__':run()
