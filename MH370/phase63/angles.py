"""A direction-change lower bound. Distances in km, speeds over WGS84. No prescribed control law."""
from pathlib import Path
import sys
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase62'))
from range62 import *
U=sat.ephem(T)[0]
S=sat.ephem(co.T2)[0]
DELTA=np.linalg.norm(U-S)
K=1/RMIN+1/SLANT
assert T==22259.928 and abs((co.T2-T)-517.515)<1e-8
assert min(np.linalg.norm(S),np.linalg.norm(U))-sat.A-13>SLANT
def slant(b,s):
    return (b+495679)*sat.C/2.e6-np.linalg.norm(s-sat.GES)
def bound_one(x,y,hlo,hhi,rule,kt,extra,fpm,early_alt=12.192):
    t,b,w=RULES[rule]
    assert t==co.T2
    assert 0<=early_alt<=13 and np.all(hhi<=13) and np.all(hlo>=0)
    early_hi=slant(18040+29*(2 if rule.endswith('2') else 1),U)
    last_lo=slant(b-w,S)
    p,_,_,_,n=sat.frame(x,y,0.)
    a=U-p;v=S-p
    r_a=np.linalg.norm(a);r=np.linalg.norm(v)
    z_a=n@a/r_a
    z=n@v/r
    g=np.sqrt(1-z*z)
    d1=kt*co.KTS*(co.T2-T)/1000
    d2=kt*co.KTS*hhi/(fpm*FPM)
    u=d2+extra
    m=d1+u
    # Surface range at T using S. The satellite increment away from the target
    # has Lipschitz constant ||U-S||/SLANT. The altitude correction is at most
    # h*cos(zenith) at the surface since distance is convex along the normal.
    before_hi=early_hi+early_alt*np.minimum(1,z_a+K*m)+(r-r_a)+m*DELTA/SLANT
    # Surface range at T2 using S. All possible points, altitudes in the bin.
    zlo=z-K*u-hhi/SLANT
    assert np.all(zlo>0)
    turn_lo=last_lo+hlo*zlo
    finish_hi=r+extra*(g+.5*K*extra)
    gmax=np.minimum(1.,g+K*u)
    # r(X) >= r(Y)+(Y-S)/r(Y) dot (X-Y) for either leg measured from Y.
    # A unit vector on the surface transported back to Y changes in R3 by
    # at most (length/RMIN). Integration costs at most length^2/(2 RMIN).
    def req(delta,dist):
        c=(delta/dist-dist/(2*RMIN))/gmax
        return np.where(c<=0,-1.,c)
    c1=req(turn_lo-before_hi,d1)
    c2=req(turn_lo-finish_hi,d2)
    possible=(c1<=1.)&(c2<=1.)
    arc=180-np.degrees(np.arccos(c1.clip(-1,1))+np.arccos(c2.clip(-1,1)))
    return np.where(possible,np.maximum(0.,arc),np.inf),c1,c2
def envelope(x,y,mode,kt,scatter,fpm,hmax=12.192):
    edge=np.arange(round(hmax/.004)+1)*.004
    assert abs(edge[-1]-hmax)<1.e-7
    loss,c1,c2=bound_one(x,y,edge[:-1],edge[1:],mode,kt,scatter,fpm)
    i=loss.argmin()
    return dict(turn=loss[i],h=round(edge[i+1],3) if np.isfinite(loss[i]) else np.nan,
            cos1=c1[i] if np.isfinite(loss[i]) else np.nan,cos2=c2[i] if np.isfinite(loss[i]) else np.nan,
            bins=int(np.sum(np.isfinite(loss))))
def extra_sites():
    a=subjects()[['id','lon','lat']].copy()
    t=targets()
    t=t[~t.id.isin(a.id)].copy()
    t['lat']=-t.south
    return pd.concat([a,t[['id','lon','lat']]],ignore_index=True)
def footprints():
    d=pd.read_csv(P.parent/'phase60'/'samples.csv.gz')
    v=d[d.retained].copy()
    # Subdivide using occupied 100 m tiles. Radius +4 m covers any point in each 5 m cell.
    v['ti']=v.i//20;v['tj']=v.j//20
    out=[]
    for (tag,i,j),s in v.groupby(['tag','ti','tj']):
        x=s.lon.mean();y=s.lat.mean()
        dist=G.inv(np.repeat(x,len(s)),np.repeat(y,len(s)),s.lon.to_numpy(),s.lat.to_numpy())[2]
        out.append(dict(id=tag,lon=x,lat=y,radius_km=(dist.max()+4.)/1000,n=len(s),ti=i,tj=j))
    return pd.DataFrame(out)
MODES=['both','union','both2','union2']
SETTINGS=[(500,0.,13800),(500,2.,13800),(550,5.,13800),(500,0.,10000),(550,5.,7000)]
def run():
    for block,t in [('sites',extra_sites()),('parts',footprints())]:
        output=[]
        for r in t.itertuples(index=False):
            for mode in MODES:
                for kt,scatter,fpm in SETTINGS:
                    for h in [6.096,9.144,12.192]:
                        ans=envelope(r.lon,r.lat,mode,kt,scatter+getattr(r,'radius_km',0.),fpm,h)
                        output.append(dict(**r._asdict(),mode=mode,kt=kt,extra=scatter,fpm=fpm,hmax=h,**ans))
        a=pd.DataFrame(output)
        a.to_csv(P/(block+'.csv.gz'),index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
        sel=['id','mode','kt','extra','fpm','hmax']
        if block=='parts':
            a=a.groupby(sel,as_index=False).agg(turn=('turn','min'))
            a.to_csv(P/'areas.csv',index=False,float_format='%.7f')
        d=a[(a.kt==500)&(a.extra==0.)&(a.fpm==13800)&(a.hmax==12.192)]
        print(block,len(t),flush=True)
        print(d[d.id.isin(subjects().id)|d.id.isin(['B0011','B0010','west1a','weekB'])].pivot(index='id',columns='mode',values='turn').round(1).to_string(),flush=True)
if __name__=='__main__':run()
