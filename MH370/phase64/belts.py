"""Necessary intervals along cross sections of a finite reference belt. No trajectory prior."""
from pathlib import Path
import sys,json
P64=Path(__file__).resolve().parent
sys.path.insert(0,str(P64.parent/'phase63'))
from angles import *
TURNS=[0,30,60,90,120,180]
CASES={
    'narrow':('both',500,0.,13800,12.192),
    'either':('union',500,0.,13800,12.192),
    'narrow2':('both2',500,0.,13800,12.192),
    'either2':('union2',500,0.,13800,12.192),
    'height20':('both',500,0.,13800,6.096),
    'height30':('both',500,0.,13800,9.144),
    'slower':('both',430,0.,13800,12.192),
    'slack':('both',500,2.,13800,12.192),
    'descent10':('both',500,0.,10000,12.192),
    'descent7':('both',500,0.,7000,12.192),
    'wide':('union2',550,5.,13800,12.192),
    'relaxed':('union2',550,5.,7000,12.192)}
def stations(step):
    y=-np.linspace(28.,40.,round(12/step)+1)
    x=90.+(y+36.)*1.38
    def f(lon):return sat.link(co.T1,lon,y,6.096,0.,0.)[0]-18400
    for _ in range(7):
        b=f(x);x-=.0001*b/(f(x+.0001)-b)
    assert abs(f(x)).max()<1.e-6
    p,_,e,n,u=sat.frame(x,y,0.)
    direction=np.degrees(np.arctan2(sat.dot(p-S,e),sat.dot(p-S,n)))%360
    return x,y,direction
def radial(x,y,rule,kt,extra,fpm,hmax,band,dh,knots=False):
    # The candidate is anywhere within 'band' km of this reference station.
    # Lipschitz enclosure over the entire ball, before inverting along any particular line.
    assert band>=0 and kt>0 and fpm>0
    _,b,w=RULES[rule]
    tlo=slant(b-w,S);thi=slant(b+w,S)
    ahi=slant(18040+29*(2 if rule.endswith('2') else 1),U)
    p,_,_,_,n=sat.frame(x,y,0.)
    a=U-p;v=S-p
    ra=np.linalg.norm(a,axis=-1)[:,None];r=np.linalg.norm(v,axis=-1)[:,None]
    za=sat.dot(n,a)[:,None]/ra
    z=sat.dot(n,v)[:,None]/r
    g=np.sqrt(1-z*z)
    edge=np.linspace(0.,hmax,int(np.ceil(hmax/dh))+1)
    if knots:hlo=hhi=edge[None,:]
    else:hlo=edge[None,:-1];hhi=edge[None,1:]
    d1=kt*co.KTS*(co.T2-T)/1000
    d2=kt*co.KTS*hhi/(fpm*FPM)
    u=band+d2+extra
    m=d1+u
    pre_hi=ahi+12.192*np.minimum(1.,za+K*m)+(r-ra)+m*DELTA/SLANT
    zlo=z-K*u-hhi/SLANT
    assert np.all(zlo>0.) and np.all(g>K*band)
    turn_lo=tlo+hlo*zlo
    turn_hi=thi+hhi*np.minimum(1.,z+K*u)
    gm=np.minimum(1.,g+K*u)
    # Convexity of ambient distance and normal curvature on pre-turn segment.
    c1=((turn_lo-pre_hi)/d1-d1/(2*RMIN))/gm
    assert np.all(c1>0.)
    available=c1<=1.
    assert np.all(available.any(axis=1))
    alpha=np.arccos(np.minimum(1.,c1))
    upper=np.where(available,turn_hi+gm*(d2+extra),-np.inf).max(axis=1)
    bottom=[]
    for angle in TURNS:
        # If only outward components are allowed, horizontal speed could still be zero.
        inward=np.maximum(0.,-np.cos(np.minimum(np.pi,alpha+np.deg2rad(angle))))
        lo=turn_lo-gm*(d2*inward+extra)-d2*d2/(2*RMIN)
        bottom.append(np.where(available,lo,np.inf).min(axis=1))
    low=np.stack(bottom)
    assert np.max(np.diff(low,axis=0))<1e-7 and np.all(low<=upper)
    return np.vstack([low,upper])
def move(x,y,axis,d):
    shape=d.shape
    p=G.fwd(*(a.ravel() for a in np.broadcast_arrays(x,y,axis,d*1000)))
    return [q.reshape(shape) for q in p[:2]]
def range_at(x,y,axis,d):
    a,b=move(x,y,axis,d)
    p=sat.frame(a,b,0.)[0]
    return np.linalg.norm(S-p,axis=-1)
def distances(x,y,axis,r,band):
    # Monotone on the strip: r' >= g_at_origin-K*band > 0.
    low=range_at(x,y,axis,np.full_like(x,-band))
    hi=range_at(x,y,axis,np.full_like(x,band))
    target=np.clip(r,low,hi)
    d=-band+2*band*(target-low)/(hi-low)
    for _ in range(3):
        z=range_at(x,y,axis,d)
        d-=.001*(z-target)/(range_at(x,y,axis,d+.001)-z)
    assert np.max(abs(range_at(x,y,axis,d)-target))<1e-6
    # Outward rounding by a millimetre; interpolation between latitudes is numerical.
    d[:-1]-=.000001;d[-1]+=.000001
    return np.clip(d,-band,band)
def shoelace(lon,lat):
    return abs(G.polygon_area_perimeter(lon,lat)[0])*1.e-6
def profiles(step=.01,dh=.024,nm=25,keys=None,save=False):
    x,y,axis=stations(step);band=nm*1.852
    lo,la=move(x,y,axis,np.full_like(x,-band))
    up,ua=move(x,y,axis,np.full_like(x,band))
    all_area=shoelace(np.r_[lo,up[::-1]],np.r_[la,ua[::-1]])
    s=[];series=[];geoms=[]
    for case in keys or CASES:
        q=CASES[case]
        r=radial(x,y,*q,band,dh)
        ds=distances(x,y,axis,r,band)
        ln,lt=move(x,y,axis,ds)
        for j,angle in enumerate(TURNS):
            ring=np.c_[np.r_[ln[j],ln[-1,::-1],ln[j,0]],np.r_[lt[j],lt[-1,::-1],lt[j,0]]]
            if G.polygon_area_perimeter(ring[:,0],ring[:,1])[0]<0:ring=ring[::-1].copy()
            area=shoelace(ring[:,0],ring[:,1])
            assert area<=all_area+1.e-5
            w=ds[-1]-ds[j]
            props=dict(case=case,mode=q[0],speed_kt=q[1],scatter_km=q[2],fpm=q[3],alt_km=q[4],nm=nm,turn=angle)
            s.append(dict(**props,step=step,dh=dh,region=all_area,area=area,removed=all_area-area,percent=area/all_area*100,
              min_width=w.min(),max_width=w.max(),inside=np.median(ds[j]),outside=np.median(ds[-1])))
            if save:
                series.append(pd.DataFrame(dict(case=case,nm=nm,turn=angle,x=x,y=y,az=axis,inner=ds[j],outer=ds[-1],
                                    x1=ln[j],y1=lt[j],x2=ln[-1],y2=lt[-1])))
                if case in ['narrow','either','wide'] and angle in [30,60,180] and nm==25:
                    geoms.append(dict(type='Feature',properties={**props,'status':'conditional outer envelope, not navigation'},
                                      geometry=dict(type='Polygon',coordinates=[ring.round(8).tolist()])))
    if save:
        merged=pd.concat(series,ignore_index=True)
        merged.to_csv(P64/f'width{nm}.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
        if geoms:
            (P64/'envelopes.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=geoms),separators=(',',':'))+'\n',encoding='utf8')
    return pd.DataFrame(s)
def run():
    t=pd.concat([profiles(nm=nm,save=True) for nm in (25,40)],ignore_index=True)
    t.to_csv(P64/'area.csv',index=False,float_format='%.8f')
    print(t[t.nm==25].pivot(index='case',columns='turn',values='percent').round(1).to_string(),flush=True)
    print(t.query("case=='narrow'")[['turn','nm','region','area','removed','inside','outside']].round(2).to_string(index=False),flush=True)
if __name__=='__main__':run()
