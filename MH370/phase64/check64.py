"""Envelope convergence, a round trip with arclength, and direct simulations in a finite belt."""
from belts import *
import shapely
def stability():
    d=pd.read_csv(P64/'area.csv')
    out=[]
    for step,dh in [(.005,.024),(.01,.004)]:
        cases=['narrow','height20','wide']
        # Bound working memory in the finer vertical comparison.
        b=profiles(step,dh,25,cases,False)
        for r in b.itertuples():
            a=d[(d['case']==r.case)&(d.turn==r.turn)&(d.nm==25)].iloc[0]
            out.append(dict(case=r.case,turn=r.turn,step=step,dh=dh,base=a.area,refined=r.area,delta=r.area-a.area,
                    shift_pct_point=r.percent-a.percent))
    t=pd.DataFrame(out)
    t.to_csv(P64/'convergence.csv',index=False,float_format='%.9f')
    print(t.groupby(['step','dh']).delta.agg(['min','max']))
    geoms=json.loads((P64/'envelopes.geojson').read_text())['features']
    for f in geoms:
        g=shapely.geometry.shape(f['geometry']);p=f['properties']
        assert g.is_valid
        a=d[(d['case']==p['case'])&(d.turn==p['turn'])&(d.nm==25)].iloc[0]
        assert abs(G.geometry_area_perimeter(g)[0]*1e-6-a.area)<.001
def controls():
    d=extra_sites().set_index('id')
    rows=[]
    for source in ['phase61/ends','phase17/bridge_finebend','phase17/bridge_slowbend','phase17/bridge_direct']:
        t=pd.read_csv(P64.parent/(source+'.csv.gz'))
        # Actual last altitude and average descent. Test all cases at actual caps, then loosen turn to next 30 deg bin.
        for a in t[t.best<=2].itertuples():
            x,y=d.loc[a.id,['lon','lat']]
            mode='both' if a.best<=1 else 'both2'
            _,_,back=G.fwd(a.x,-a.s,a.b,a.kt*co.KTS*co.DURATION)
            da=abs(a.angle)+abs((back-a.b)%360-180)
            k=np.searchsorted(TURNS,min(da,180))
            fpm=a.h2*1000/(a.time*FPM)
            speed=max(a.v0,a.kt)
            # Deliberately move the reference point by up to 46 km in random directions.
            j=len(rows);x0,y0,_=G.fwd(x,y,j*137.507764,(7919*j)%46000)
            v=radial(np.array([x0]),np.array([y0]),mode,speed,.0001,fpm,a.h2,46.3,.024)
            r=np.linalg.norm(S-sat.frame(x,y,0.)[0])
            ok=min(r-v[k,0],v[-1,0]-r)
            assert ok>=-1.e-6
            rows.append(dict(source=source,id=a.id,group=a.group,kt=speed,h=a.h2,fpm=fpm,turn=TURNS[k],mode=mode,slack=ok))
    b=pd.DataFrame(rows)
    b.to_csv(P64/'checks.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    print(len(b),b.slack.describe())
if __name__=='__main__':controls();stability()
