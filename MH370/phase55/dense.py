"""Validate the screen without assigning a 100 m cell-centre profile to all 400 sonar samples."""
from robust import *
import rasterio.features as feats
from shapely.geometry import shape,mapping
import shapely as sh
from affine import Affine
from scipy.ndimage import binary_erosion
def shortlist():
    b=pd.read_csv(P55/'ranking.csv')
    use=b[((b.scope=='total')&(b['rank']<=6))|((b.scope=='b10')&(b['rank']<=5))].drop_duplicates('tag')
    for r in use.itertuples():yield r.tag,r.x,r.y
    yield from list(load_sites())[:4]
def full(x,y,R=1500,angles=ANGLES):
    f=profile(x,y,'ga',R);g=profile(x,y,'gmrt',R)
    cube=[];valid=[]
    for fn in [f,g]:
        raw=[]
        for c in angles:
            v=fn(c)[:,2:]
            good=v[:,-1,0].max(0)<255
            u=v.min((0,1))
            del v
            valid.append(good);raw.append(u)
        cube.append(np.minimum.reduce(raw))
    return np.stack(cube),np.logical_and.reduce(valid)
def package(tag,x,y,R=1500):
    name=CDIR/f'fine_{tag}.npz'
    if not name.exists():
        disk,sg,dark,v=view(x,y,R)
        lo,ok=full(x,y,R)
        seen=np.stack([np.isfinite(v[k]) for k in LABEL])
        values=np.stack([v[k] for k in LABEL])
        dark32=np.nan_to_num(values,nan=0).max(0)<=32
        np.savez_compressed(name,disk=disk,single=sg,weak=dark,lo=lo,ok=ok,seen=seen,
                   dark32=dark32&seen.any(0),any_echo=np.nan_to_num(values,nan=0).max(0).astype('u1'))
    return dict(np.load(name))
def geom(d,alt=125,obj=2):return (d['lo'][:,Z.index(obj)].min(0)>H.index(alt))&d['ok']
def mask(d,alt=125,obj=2):return geom(d,alt,obj)&d['weak']&d['single']
def geo_transform(x,y,R):
    e,n=data.scales(y)
    return Affine(5/e,0,x-R/e,0,-5/n,y+R/n)
def polygons(d,tag,x,y,R):
    m=mask(d)&d['disk']
    t=geo_transform(x,y,R)
    feats0=[]
    lab,n=label(m)
    slices=find_objects(lab)
    for poly,i in feats.shapes(lab.astype('int32'),mask=m,transform=t):
        i=int(i)
        sy,sx=slices[i-1];mm=lab[sy,sx]==i
        if mm.sum()<40:continue
        c=shape(poly)
        r0,j0=np.where(mm)
        a,b=t*(j0+sx.start+.5,r0+sy.start+.5)
        u,v=a.mean(),b.mean()
        distance=distance_transform_edt(np.pad(mm,1))[1:-1,1:-1]
        ci,cj=np.unravel_index(distance.argmax(),distance.shape)
        cx,cy=t*(sx.start+cj+.5,sy.start+ci+.5)
        # The polygon remains at the 5 m grid precision including holes.
        assert c.is_valid or sh.make_valid(c).area>0
        c=sh.make_valid(c)
        c=sh.simplify(c,1.e-10)
        props=dict(tag=tag,part=i,area_km2=float(mm.sum()*25.e-6),x=u,y=v,arc_km=float(exact(u,v,6.096)),
                  inner_x=cx,inner_y=cy,inside_m=float(distance.max()*5),dx=(sx.stop-sx.start)*5,dy=(sy.stop-sy.start)*5)
        feats0.append(dict(type='Feature',geometry=mapping(c),properties=props))
    return feats0
def outlines():
    rows=[];pieces=[];sensitivity=[]
    start=time.time()
    for tag,x,y in shortlist():
        d=package(tag,x,y)
        disk,sg=d['disk'],d['single']
        ok=d['ok']&disk
        q=mask(d)&disk
        pieces.extend(polygons(d,tag,x,y,1500))
        g=geom(d)&disk
        def km(m):return np.sum(m)*25e-6
        w=ok&sg&d['weak']
        r=dict(tag=tag,x=x,y=y,known=km(ok),disk=km(disk),one=km(sg&disk),single_low=km(sg&disk&d['weak']),
           known_low=km(w),geometric=km(g),geometry_s=km(g&sg),multi=km(g&(d['seen'].sum(0)>=2)),
           nominal=km(q),all_low=km(g&d['weak']),n32=km(g&sg&d['dark32']),unknown=km(disk&~d['ok']&sg&d['weak']),
           ga=km((d['lo'][0,1]>1)&w),gmrt=km((d['lo'][1,1]>1)&w),
           inner_m=distance_transform_edt(q).max()*5)
        for i,key in enumerate(LABEL):
            v=d['seen'][i]
            r[key]=km(q&v)
            if q.any() and v.any():
                vdist=distance_transform_edt(~v)[q]*5
                r[key+'_min'],r[key+'_med'],r[key+'_max']=np.percentile(vdist,[0,50,100])
                for m in [100,300,500]:r[f'{key}_{m}']=np.sum(vdist>m)*25.e-6
        if q.any():
            j,i=np.where(q);e,n=data.scales(y)
            u=x+((i+.5)*5-1500).mean()/e
            v=y-((j+.5)*5-1500).mean()/n
            r.update(mx=u,my=v,km_to_arc=exact(u,v,6.096))
        for alt in H:
            for obj in Z:
                v=geom(d,alt,obj)&disk
                sensitivity.append(dict(tag=tag,alt=alt,obj=obj,terrain=km(v),one=km(v&sg),weak=km(v&d['weak']),nominal=km(v&sg&d['weak'])))
        rows.append(r)
        print(tag,round(time.time()-start,1),round(km(q),5),flush=True)
    b=pd.DataFrame(rows)
    b.to_csv(P55/'fine.csv',index=False,float_format='%.9f')
    pd.DataFrame(sensitivity).to_csv(P55/'sensitivity.csv',index=False,float_format='%.9f')
    pieces.sort(key=lambda f:-f['properties']['area_km2'])
    pd.DataFrame([f['properties'] for f in pieces]).to_csv(P55/'components.csv',index=False,float_format='%.9f')
    (P55/'areas.geojson').write_text(json.dumps(dict(type='FeatureCollection',name='Geometry checks only, 1700 m spacing; not an aircraft location',features=pieces),separators=(',',':'))+'\n',encoding='utf8')
    print(b[['tag','known','known_low','geometric','nominal','all_low','n32','unknown','inner_m','Tow','AUV','AUV_min']].round(4).to_string(index=False))
if __name__=='__main__':outlines()
