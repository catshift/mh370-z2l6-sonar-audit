"""Compare drawn line widths and georegistration sensitivity. No inference of sonar swaths.
Uses derived color statistics only. Map credit in REPORT.md.
"""
from overlay import *
from streams import ships,capline
LINES={'A':((383.,337.),(402.,319.)),'B':((395.,352.),(416.,332.)),
       'crossNW':((642.,70.),(668.,96.)),'crossSE':((683.,111.),(716.,142.)),
       'short':((667.,172.),(681.,185.)),'local':((415.,319.),(429.,332.))}
def onto(arr,a,b):
    e=b-a;length=np.linalg.norm(e);e=e/length
    return (arr-a)@e,(arr-a)@np.array([-e[1],e[0]]),length
def estimate(name,endpts):
    im=photo()
    a,b=np.asarray(endpts)
    yy,xx=np.mgrid[int(min(a[1],b[1]))-9:int(max(a[1],b[1]))+10,int(min(a[0],b[0]))-9:int(max(a[0],b[0]))+10]
    r=np.column_stack([xx.ravel(),yy.ravel()])
    v=im[yy,xx].reshape(-1,3)
    t,x,l=onto(r,a,b)
    use=(abs(x)<2.7)&(t>=2.)&(t<=l-2.)&(v.max(axis=1)<120)
    R=r[use];w=(180.-v[use].max(axis=1))/180.
    center=np.average(R,axis=0,weights=w)
    e=np.linalg.eigh(np.cov(R.T,aweights=w))[1][:,-1]
    if (b-a)@e<0:e=-e
    a=center+e*((a-center)@e);b=center+e*((b-center)@e)
    t,x,l=onto(r,a,b)
    bg=np.median(v[(abs(x)>3.25)&(abs(x)<4.7)&(t>=2.5)&(t<=l-2.5)],axis=0)
    ink=np.percentile(v[(abs(x)<.64)&(t>=2.5)&(t<=l-2.5)],10,axis=0)
    # Project colors on segment between local cyan fill and dark ink.
    fill=bg-ink
    def proj(rgb):
        y=((rgb-ink)@fill)/(fill@fill)
        offset=np.linalg.norm(rgb-(ink+y[...,None]*fill),axis=-1)
        return 1.-np.clip(y,0,1),offset
    darkness,error=proj(v)
    grid=np.linspace(-5,5,201)
    along=np.linspace(-4,l+4,round(l+8)*4+1)
    u=a+along[:,None,None]*e+grid[None,:,None]*np.array([-e[1],e[0]])
    c=np.stack([map_coordinates(im[...,k],u[...,::-1].transpose(2,0,1),order=1) for k in range(3)],axis=-1)
    shadow,e1=proj(c)
    width=np.trapezoid(shadow,x=grid,axis=1)
    mw=(abs(grid)<=1.9)
    core=(abs(grid)<=.25)
    on=(t>2.)&(t<l-2.)&(abs(x)<=2.0)
    inside=(along>2.)&(along<l-2.)
    trace=pd.DataFrame(dict(line=name,t=along,rel=along/l,width=width,center=shadow[:,core].mean(1),
                      coreMaxOff=e1[:,mw].max(1),coreMinDark=shadow[:,core].min(1)))
    out=[]
    for cut in [1.5,2.5,4.]:
        use=(along>cut)&(along<l-cut)
        sel=(abs(x)<2.5)&(t>=cut)&(t<=l-cut)
        center=use[:,None]&np.broadcast_to(core,shadow.shape)
        out.append(dict(line=name,cut=cut,length=l,x0=a[0],y0=a[1],x1=b[0],y1=b[1],raw_n=sel.sum(),
                    median_width=np.median(width[use]),width10=np.quantile(width[use],.1),width90=np.quantile(width[use],.9),
                    integral_px=darkness[sel].sum()/(l-2*cut),full_dark=(darkness[sel]>.75).sum()/(l-2*cut),
                    central_bright=(shadow[center]<.5).mean(),off30=(error[sel]>30).sum(),high_off=error[sel].max(),
                    ink_lum=ink.mean(),blue_lum=bg.mean()))
    return out,trace
def lines():
    rows=[];traces=[]
    for k,v in LINES.items():
        d,t=estimate(k,v)
        rows+=d;traces.append(t)
    x=pd.DataFrame(rows)
    x.to_csv(ROOT/'stroke_test.csv',index=False,float_format='%.6f')
    pd.concat(traces,ignore_index=True).to_csv(ROOT/'profiles.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    print(x[x.cut==2.5][['line','median_width','width10','width90','integral_px','central_bright','off30','high_off']].round(3).to_string(index=False))
def survey():
    t=ships().query('inbox').copy()
    t=t[(t.leg!=4)|(t.utc.between('2026-12-06T00:00Z','2026-12-12T19:00Z'))]
    p=sh.points(*base.xy(t.lon.values,t.lat.values))
    a=cov('OI18')
    g=capline(5)
    rows=[]
    for model in models2():
        for k in 'AB':
            line=shape('slash'+k,model)
            t['km']=sh.distance(p,line)
            t['along']=sh.line_locate_point(line,p,normalized=True)
            for leg,d in t.groupby('leg'):
                for group,y in [('all',d),('slow',d[d.kts<4])]:
                    z=y[y.km<=5.]
                    rows.append(dict(line=k,model=model,leg=leg,group=group,length=line.length,
                          beyond18=line.difference(a).length,clearance=line.distance(a.boundary),cap=line.distance(g),
                          n=len(y),n2=(y.km<=2).sum(),n5=len(z),min_km=y.km.min(),
                          first=z.utc.min(),last=z.utc.max(),low=z.kts.min(),high=z.kts.max(),
                          min_progress=z.along.min(),max_progress=z.along.max()))
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'stroke_ship.csv',index=False,float_format='%.6f')
    print(q.groupby('line')[['beyond18','clearance','cap']].agg(['min','max']).round(3))
    print(q[(q.group=='all')&q.leg.isin([1,4])].groupby(['line','leg'])[['n2','n5','min_km']].agg(['min','max']).round(3))
if __name__=='__main__':lines();survey()
