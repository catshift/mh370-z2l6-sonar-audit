"""Replay both directions in geodesic coordinates. An unknown ray never counts as blocked."""
from transfer import *
from pass59 import values
def model60(tag,t,angle):
    v=np.broadcast_arrays(t['x'][None,:,None],t['y'][None,:,None],angle+np.array([90.,-90.])[:,None,None],
                          np.arange(201)[None,None,:]*5)
    xx,yy,_=G.fwd(*[z.ravel() for z in v])
    h1=values('ga',xx,yy)
    gx,gy,z=alt56(tag)
    h2=sample(z,[index(yy,gy),index(xx,gx)],order=1,cval=np.nan)
    return [h.reshape(v[0].shape) for h in [h1,h2]]
def screen(row):
    tag=row.tag
    t=dict(np.load(C60/f'{tag}_samples.npz'))
    phases=list(range(-100,101,25))
    output=[];stat=[]
    robust=np.ones((len(H),len(Z),row.npts),bool)
    certain=np.ones(row.npts,bool);test=None
    for delta in [-3,0,3]:
        angle=row.axis+delta
        s=model60(tag,t,angle)
        a=np.deg2rad(angle-53)
        cross=(t['across']-row.phase)*np.cos(a)-t['along']*np.sin(a)
        for ib,obj in enumerate(Z):
            sensors=[horizon(h,obj) for h in s]
            for ia,alt in enumerate(H):
                sweep=[]
                for shift in phases:
                    u=(shift-cross+850)%1700-850
                    r=sight(u,sensors,alt)
                    hidden=r['hidden'];robust[ia,ib]&=hidden
                    if obj==2 and alt==125:
                        certain&=r['clear']
                        part=dict(tag=tag,delta=delta,shift=shift,n=row.npts,distance=np.median(abs(u)),
                           clear=r['clear'].sum(),hidden=hidden.sum(),unknown=r['unknown'].sum(),disagree=r['disagree'].sum(),
                           overlap=r['overlap'].sum(),near200=r['near200'].sum(),under=r['under'].sum())
                        output.append(part)
                        if shift==0 and delta==0:test=hidden.copy()
    assert not (certain&robust[1,1]).any()
    for ia,alt in enumerate(H):
        for ib,obj in enumerate(Z):
            m=robust[ia,ib]
            stat.append(dict(tag=tag,alt=alt,obj=obj,total=row.npts,n=m.sum(),km=m.sum()*25.e-6))
    m=robust[1,1]
    np.savez_compressed(C60/(tag+'_retained.npz'),mask=robust,clear=certain,central=test)
    d=pd.DataFrame(output)
    z=d.query('delta==0 and shift==0').iloc[0]
    info=dict(tag=row.tag,group=row.tag[0],x=row.x,y=row.y,arc=row.arc,axis=row.axis,stability=row.stability,
              phase=row.phase,total=row.npts,distance=z.distance,clear=z.clear,hidden=z.hidden,unknown=z.unknown,
              disagree=z.disagree,near200=z.near200,overlap=z.overlap,under=z.under,minimum=d.hidden.min(),maximum=d.hidden.max(),
              always=certain.sum(),survive=m.sum(),km=m.sum()*25.e-6,resistant=robust[2,2].sum()*25.e-6)
    if m.any():
        info.update(cx=t['x'][m].mean(),cy=t['y'][m].mean())
    return output,stat,info
def run():
    a=pd.read_csv(P60/'sites.csv')
    parts=[];stats=[];info=[]
    for row in a[a.supported].itertuples():
        p,s,i=screen(row)
        parts.extend(p);stats.extend(s);info.append(i)
    d=pd.DataFrame(info)
    for key,v in [('pairs',pd.DataFrame(parts)),('sweep',pd.DataFrame(stats)),('summary',d)]:
        v.to_csv(P60/(key+'.csv'),index=False,float_format='%.9f')
    print(d[['tag','x','y','arc','total','distance','hidden','under','near200','always','survive','km','resistant']].round(4).to_string(index=False))
if __name__=='__main__':run()
