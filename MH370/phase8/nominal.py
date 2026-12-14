"""Estimate the orientation of the zero-BFO line. Figures constrain a convention, not SDU firmware."""
from contours import *
from scipy.optimize import brentq
R0=35788.12
R1=R0+422
def model(t,x,y,h,H,lon=64.5):
    ofs=link(t,x,y,h,np.array([0.,1.,0.]),np.array([0.,0.,1.]),nom=frame(lon,0.,H)[0])[1]
    u,v=ofs[1:]-ofs[0]
    return ofs[0],u,v,-u/v
def orientation(a):
    x0,y0,x1,y1=a[132]['rect']
    colors={}
    for j in range(133,248):colors.setdefault(a[j]['color'],[]).append(a[j])
    rows=[]
    for i,items in enumerate(colors.values()):
        xy=np.unique(pts(items),axis=0)
        x,y=xy.T
        theta=(x-x0)*360*R/(x1-x0)
        speed=(300+200*(y1-y)/(y1-y0))*1852/3600
        u,v=speed*np.sin(theta),speed*np.cos(theta)
        # Group the two visible arms by the opposite-slope baseline in the text.
        # A second check below uses raw contour geometry without branch identification.
        s=link(6062.906,93.6,-1.,9.144,u,v)[1]-111
        for sig in [-1,1]:
            ok=sig*s>0
            if not ok.any():continue
            m,b=np.polyfit(u[ok],v[ok],1)
            spread=lambda m:np.std(v[ok]-m*u[ok])
            fn=lambda H:model(6062.906,93.6,-1.,9.144,H)[3]
            eff=brentq(lambda H:fn(H)-m,35000.,37000.)
            rows.append(dict(level=i+1,sign=sig,n=ok.sum(),slope=m,intercept=b,angle=np.degrees(np.arctan(-m)),
               km=eff,sd=spread(m),sd_nominal=spread(fn(R0)),sd_offset=spread(fn(R1))))
    q=pd.DataFrame(rows)
    assert len(q)==31
    q.to_csv(ROOT/'convention_branches.csv',index=False,float_format='%.8f')
    print(q[['slope','angle','km','sd','sd_nominal','sd_offset']].agg(['min','median','max']).round(6).to_string())
    return q
def axis(a):
    x0,y0,x1,y1=a[132]['rect']
    # Intersect each symmetric contour with horizontal speed slices. No BFO formula used.
    colors={}
    for j in range(133,248):colors.setdefault(a[j]['color'],[]).append(a[j])
    rows=[]
    for i,items in enumerate(colors.values()):
        for kt in np.arange(302.6,499.7,4.):
            target=y1-(y1-y0)*(kt-300)/200
            xx=[]
            for item in items:
                for op,p,r in item['items']:
                    if min(p.y,r.y)<=target<max(p.y,r.y):
                        v=p.x+(r.x-p.x)*(target-p.y)/(r.y-p.y)
                        xx.append((v-x0)*360/(x1-x0))
            if len(xx) in (2,4):
                # Midpoints are at the same axis for either sign. Use outermost only.
                rows.append(dict(level=i+1,kt=kt,left=min(xx),right=max(xx),angle=.5*(max(xx)+min(xx))-180))
    q=pd.DataFrame(rows)
    print(len(q),'mid angles',np.round(np.percentile(q.angle,[1,50,99]),5))
    q.groupby('level').agg(n=('angle','size'),median=('angle','median'),minimum=('angle','min'),maximum=('angle','max')).to_csv(ROOT/'convention_midpoints.csv',float_format='%.6f')
    return q
def sensitivity(target):
    rows=[]
    for x,y,h in [(93.6,-1.,9.144),(93.55,-1.,9.144),(93.65,-1.,9.144),(93.6,-1.5,9.144),(93.6,-.5,9.144),
                  (93.6,-1.,0.),(93.6,-1.,11.)]:
        def angle(H,nom=64.5):return np.degrees(np.arctan(-model(6062.906,x,y,h,H,nom)[3]))
        eff=brentq(lambda H:angle(H)-target,34500,37500)
        effective_lon=brentq(lambda lon:angle(R1,lon)-target,64,65)
        rows.append(dict(lon=x,lat=y,h=h,measured_deg=target,nom_deg=angle(R0),plus_deg=angle(R1),
                      implied_height=eff,implied_east_plus=effective_lon))
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'convention_sensitivity.csv',index=False,float_format='%.6f')
    print(q.round(5).to_string(index=False))
def validation(a):
    x0,y0,x1,y1=a[2]['rect']
    ref=pd.read_csv(ROOT/'check_late_turn.csv').iloc[0];rows=[]
    for k,speed in zip([183,184,185],[250,450,500]):
        xy=np.unique(pts([a[k]]),axis=0)
        x,y=xy.T
        th=(x-x0)*400*R/(x1-x0)
        r=(y1-y)*100/(y1-y0)-10
        F=np.column_stack((np.ones_like(x),np.sin(th),np.cos(th)))
        c=np.linalg.lstsq(F,r,rcond=None)[0]
        err=np.std(F@c-r)
        for H in (R0,R1):
            for alt in (9.144,10.668):
                for v in [420,480,520]:
                    z=pd.read_csv(ROOT/'radar_map.csv').iloc[14]
                    xx,yy,_=Geod(ellps='WGS84').fwd(z.lon_last,z.lat_last,z.course,v*1852*(2393-1332.207)/3600)
                    b,u,n,m=model(2393.,xx,yy,alt,H)
                    sim=np.array([b-88,u*speed*1852/3600,n*speed*1852/3600])
                    rows.append(dict(kt=speed,H=H,alt=alt,early_kt=v,n=len(x),sd=err,
                        observed_base=c[0],observed_e=c[1],observed_n=c[2],
                        delta_base=sim[0]-c[0],delta_e=sim[1]-c[1],delta_n=sim[2]-c[2],
                        rmse=np.sqrt(np.mean((F@sim-r)**2))))
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'convention_late.csv',index=False,float_format='%.7f')
    print(q.groupby(['H','kt']).rmse.agg(['min','median','max']).round(4).to_string())
    table=J['jon_table9_check']['rows']
    t=np.array([sec(a[0]) for a in table])
    y,x,tr,sp,*_=np.array([row[1:] for row in table]).T
    p=pd.DataFrame(dict(utc=[a[0] for a in table]))
    for tag,H in [('nominal',R0),('plus',R1)]:
        z=link(t,x,y,np.where(sp>0,10.668,0.),sp*np.sin(tr*R)/3.6,sp*np.cos(tr*R)/3.6,nom=frame(64.5,0.,H)[0])[1]
        p[tag]=z-np.array([a[-2] for a in table])
    print('Ashton RMSE',np.sqrt(p.iloc[:,1:].pow(2).mean()).round(4).to_dict())
    p.to_csv(ROOT/'convention_ashton.csv',index=False,float_format='%.6f')
if __name__=='__main__':
    with fitz.open(fetch('springer')) as f:
        a=f[45].get_drawings()
        q=orientation(a)
        r=axis(a)
        assert abs(q.angle.median()-r.angle.median())<.005
        sensitivity(r.angle.median())
        validation(f[44].get_drawings())
