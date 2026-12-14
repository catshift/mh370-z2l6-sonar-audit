"""Compare link outputs against equal-likelihood contours in DSTG Figures 5.6 and 5.7."""
from sat import *
from signals import fitz,fetch
from pyproj import Geod
def pts(a):
    return np.array([list(p) for k in a for item in k['items'] for p in item[1:]])
def chart57(a):
    rows=[]
    for col,start,stop,box in [('bto',3,83,2),('bfo',133,248,132)]:
        x0,y0,x1,y1=a[box]['rect']
        colors={}
        for j in range(start,stop):colors.setdefault(a[j]['color'],[]).append(a[j])
        assert len(colors)==20
        for i,items in enumerate(colors.values()):
            xy=np.unique(pts(items),axis=0)
            x,y=xy.T;x=(x-x0)/(x1-x0);y=(y1-y)/(y1-y0)
            if col=='bto':
                xx=92.5+2*x;yy=-1.5+y
                v=link(6062.906,xx,yy,9.144,0,0)[0]-11500
            else:
                angle=360*x*R;speed=(300+200*y)*1852/3600.
                v=link(6062.906,93.6,-1.,9.144,speed*np.sin(angle),speed*np.cos(angle))[1]-111
            # A contour may have only one side visible. Separate two widely spaced branches.
            vs=np.sort(v)
            k=np.argmax(np.diff(vs))+1
            gap=vs[k]-vs[k-1]
            sides=(vs[0]<0<vs[-1]) and gap>(2. if col=='bto' else .4)
            if sides:
                neg=np.median(vs[:k]);pos=np.median(vs[k:])
                center=(neg+pos)*.5
                resid=vs-np.where(vs<center,neg,pos)
                assert np.max(abs(resid))<gap/2
                mag=(pos-neg)*.5
            else:
                center=mag=np.nan
                pos=np.median(vs);neg=np.nan
                resid=vs-pos
            rows.append(dict(measure=col,order=i+1,n=len(v),gap=gap,high=pos,low=neg,center=center,magnitude=mag,
                max_error=np.max(abs(resid)),mad=np.median(abs(resid))))
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'check_contours.csv',index=False,float_format='%.7f')
    print(q.groupby('measure')[['center','max_error','mad']].agg(['count','median','min','max']).round(5).to_string())
    return q
def chart56(a):
    # Late-turn dashed lines, 18:39 BFO residual with level flight. The position used in
    # the original is not given, so use a transparent continuation at 480 kt for this comparison.
    x0,y0,x1,y1=a[2]['rect']
    q=pd.read_csv(ROOT/'radar_map.csv').iloc[14]
    x,y,_=Geod(ellps='WGS84').fwd(q.lon_last,q.lat_last,q.course,480*1852*(2393-1332.207)/3600.)
    rows=[]
    for k,kt in zip([183,184,185],[250,450,500]):
        xy=np.unique(pts([a[k]]),axis=0)
        track=(xy[:,0]-x0)*400/(x1-x0)
        target=(y1-xy[:,1])*100/(y1-y0)-10.
        sp=kt*1852/3600
        sim=link(2393.,x,y,9.144,sp*np.sin(track*R),sp*np.cos(track*R))[1]-88.
        delta=sim-target
        rows.append(dict(speed=kt,n=len(sim),lon=x,lat=y,center=np.median(delta),max_error=np.max(abs(delta)),
                         rms=np.mean(delta**2)**.5,residual_range=np.ptp(delta),track_at_min=track[target.argmin()],
                         reference_min=target.min(),calculated_min=sim.min(),reference_max=target.max(),calculated_max=sim.max()))
    q=pd.DataFrame(rows);q.to_csv(ROOT/'check_late_turn.csv',index=False,float_format='%.7f')
    print(q.round(3).to_string(index=False))
    return q
if __name__=='__main__':
    with fitz.open(fetch('springer')) as d:
        chart56(d[44].get_drawings())
        chart57(d[45].get_drawings())
