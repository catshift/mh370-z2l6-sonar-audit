"""Measure coincidence with a proposal under post-selection and map translations."""
from cross import *
from contextlib import ExitStack
def buffered(ids,a):
    # For each of the five tested points, translate by one kilometre in the cardinal directions.
    x,y=a.x.values,a.y.values
    out=np.zeros(len(a),bool)
    good=ids.copy()
    for bearing in (0.,90.,180.,270.):
        u,v,_=G.fwd(x[good],y[good],np.full(len(good),bearing),np.full(len(good),1000.))
        prev,_=pixels(m,u,v)
        good=good[prev&~r.sh.contains_xy(old,*r.base.xy(u,v))]
    out[good]=True
    return out
def direct_radius(row,raw):
    x,y=row.x,row.y
    # Bound a 1-km disk by a 1.03-km box, at these latitudes.
    dx,dy=st.scales(y)
    dist=1001.
    for key,z in raw.items():
        f=z.transform
        u,v=(x-f.c)/f.a,(y-f.f)/f.e
        nx=int(1030./(dx*f.a))+3;ny=int(-1030./(dy*f.e))+3
        j=np.arange(max(0,int(v)-ny),min(z.height,int(v)+ny+1))
        i=np.arange(max(0,int(u)-nx),min(z.width,int(u)+nx+1))
        if not len(j) or not len(i):continue
        a=st.readij(z,i,j)
        yy,xx=np.nonzero(st.usable(a))
        if not len(yy):continue
        X=((i[xx]+.5)*f.a+f.c);Y=((j[yy]+.5)*f.e+f.f)
        # A metric prefilter with extra margin, then exact WGS84 for potential violations.
        d=np.hypot((X-x)*dx,(Y-y)*dy)
        sel=np.flatnonzero(d<min(dist+1,1002.))
        if not len(sel):continue
        L=G.inv(X[sel],Y[sel],np.full(len(sel),x),np.full(len(sel),y))[2]
        dist=min(dist,L.min())
    return dist
def evaluate():
    global m,old
    s=time.monotonic()
    a=sites()
    m=st.Measure(0)
    old=r.combo().buffer(2.)
    se=r.o.shape('SE')
    week=r.cov('OI18');blue=r.o.shape()
    for g in (se,week,old,blue):r.sh.prepare(g)
    x,y=a.x.values,a.y.values
    u,v=r.base.xy(x,y)
    gap,in_grid=pixels(m,x,y)
    off=gap&~r.sh.contains_xy(old,u,v)
    stable=buffered(np.flatnonzero(off),a)
    assert stable.sum()==1185
    sel=r.sh.contains_xy(se,u,v)
    slide=r.sh.contains_xy(blue,u,v)
    hist=r.sh.contains_xy(week,u,v)
    corner=(a.rule==2)&(a.level==3)&(a.fl==390.)&a.err.isin([1,4])&a.warm.isin([0,1,2])
    masks=dict(all=np.ones(len(a),bool),grid=in_grid,empty=gap,no18=gap&~hist,no_blue=gap&~slide,residual=off,stable=stable,corner=corner,matching=(a.rule==2))
    rows=[]
    for name in r.o.models2():
        z=r.o.shape('SE',name);r.sh.prepare(z)
        t=r.sh.contains_xy(z,u,v)
        for k,mask in masks.items():
            rows.append(dict(variant=name,group=k,n=int(np.sum(mask)),inside=int((mask&t).sum()),share=float((mask&t).sum()/np.sum(mask))))
    data=pd.DataFrame(rows);data.to_csv(D/'limits.csv',index=False,float_format='%.8f',lineterminator='\n')
    print(data.query("variant=='terrain'").round(4).to_string(index=False),flush=True)
    q=a.loc[stable].copy().reset_index(drop=True)
    pts=r.sh.points(*r.base.xy(q.x.to_numpy(),q.y.to_numpy()))
    for label,g in [('slide',blue),('week',week),('old',old),('se',se),('p25',r.cov('ship25'))]:
        q[label]=r.sh.distance(g.boundary,pts)*np.where(r.sh.contains(g,pts),-1,1)
    q['s'],q['r']=r.arc.offset(q.x.values,q.y.values)
    q['se_all']=True
    for name in r.o.models2():
        z=r.o.shape('SE',name);q['se_all']&=r.sh.contains(z,pts)
    # Control: shift points instead of a polygon, at local arc normal and tangent bearings.
    az=r.arc.normal(q.s.values)[1]
    controls=[]
    for name,alpha,step in [('across',az,2),('along',az-90.,20)]:
        for k in range(-10,11):
            dx,dy,_=G.fwd(q.x.values,q.y.values,alpha,np.full(len(q),k*step*1000.))
            inside=r.sh.contains_xy(se,*r.base.xy(dx,dy))
            controls.append(dict(direction=name,km=k*step,n=len(q),inside=int(inside.sum())))
    tests=pd.DataFrame(controls)
    tests.to_csv(D/'translation.csv',index=False,lineterminator='\n')
    print('peak counts',tests.loc[tests.groupby('direction').inside.idxmax()].to_dict('records'),flush=True)
    # Nearest slow surface fix by leg, to query records only.
    for name,f in r.blocks():
        if not name.startswith('leg') and name!='dec':continue
        p=r.positions(f)
        from scipy.spatial import cKDTree
        q[name]=cKDTree(r.sh.get_coordinates(p)).query(r.sh.get_coordinates(pts))[0]
    q['min_early']=q[['leg1','leg2','leg3']].min(axis=1)
    print('min early',q.min_early.quantile([0,.5,.95]).values,flush=True)
    with ExitStack() as stack:
        raw={k:stack.enter_context(st.rio.open(st.tif(k))) for k in st.fixedkeys}
        q['native_1km']=[direct_radius(z,raw) for z in q.itertuples()]
    # LAEA distances for schematic boundaries only. A 5 m guard for projection and linearisation.
    q['disk_check']=(q.old>=1.005)&(q.native_1km>1000.)
    print(q[['old','slide','se','r','native_1km','min_early']].describe().round(3).to_string(),flush=True)
    print('passes',int(q.disk_check.sum()),int(q.se_all.sum()),round(time.monotonic()-s,1),flush=True)
    q.to_csv(D/'disk.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':evaluate()
