"""Cross-track test for the labeled sources. The labels are already known, so this is validation only."""
from positions import *
from scipy.optimize import minimize_scalar
def coord(x,y):
    def angle(q):return q//10000+(q//100%100)/60+q%100/3600
    return angle(x),angle(y)
WAY=dict(IGOGU=coord(942500,73101),NILAM=coord(955836,64523),LAGOG=coord(915950,83539),
         VATMO=coord(812700,134200),GURAS=coord(804954,140005),IDASO=coord(833323,123935),
         BIKEN=coord(883151,101221),BUNTA=o.A1[0],IKELA=o.A1[1])
def check():
    a=pd.read_csv(o.HOME/'route.csv').query('radius==1.5').set_index('label')
    b=pd.read_csv(o.HOME/'positives.csv').query('inner==3').set_index('id')
    rows=[]
    h=pd.read_csv(o.HOME/'heights.csv')
    for name,p1,p2,decl_fl in [('UAE405','NILAM','IGOGU',340),('UAE343','IGOGU','LAGOG',340),
                     ('MH195','VATMO','IDASO',0),('MH195','GURAS','IDASO',0),('MH370_06','BUNTA','IKELA',370)]:
        if name in a.index:
            r=a.loc[name]
            u=o.ecef(r.x,r.y,0.)
            t=brentq(lambda t:normal(u,t)-ZERO,BEGIN,END)
            epoch=7
            v=rv(t)[0]
        else:
            epoch=2 if name=='MH195' else 6
            r=b[b.index.str[11:13].astype(int)==epoch].iloc[0]
            date=o.EPOCH[epoch]
            t=(date-dt.datetime(2014,3,epoch)).total_seconds()
            v=o.coord(date,min(o.elements(),key=lambda k:abs(k[0]-o.ordinal(date)))[1])[0]
        pt=r.x,r.y
        line=(WAY[p1],WAY[p2])
        for f in [0,300,320,330,340,350,360,370,380,390,400,410]:
            alt=0
            if f:
                if epoch==7:alt=height(*pt,t,f)
                else:alt=h[(h.day==epoch)&(h.fl==f)].h_km.iloc[0] if f!=340 else np.interp(f,h[h.day==epoch].fl,h[h.day==epoch].h_km)
            x,y=o.point(pt,v,alt)
            z=o.line_dist(x,y,line)
            az1,_,d=G.inv(x,y,*line[1])
            rows.append(dict(flight=name,begin=p1,end=p2,sec=t,airway_fl=decl_fl,fl=f,
                alt=alt,peak_x=pt[0],peak_y=pt[1],peak=r.peak,snr=r.snr,air_x=x,air_y=y,
                shift=o.geod(*pt,x,y),towards_end=az1%360,**z))
    out=pd.DataFrame(rows)
    out.to_csv(D/'airways.csv',index=False,float_format='%.10g')
    print(out[(out.fl==0)|(out.fl==out.airway_fl)|((out.flight=='MH195')&(out.fl==370))]
         [['flight','begin','end','fl','air_x','air_y','shift','cross_km','bearing','towards_end']].round(4).to_string(index=False))
def timing():
    a=pd.read_csv(D/'positions.csv')
    b=pd.read_csv(D/'photometry.csv').query("flight=='UAE435' and zone=='strip' and kind=='ray'").iloc[0]
    q=a[(a.flight=='UAE435')&a.kind.str.startswith('project')].copy()
    k=q.from_speed.to_numpy()
    az,_,dist=G.inv(*np.broadcast_arrays(q.ground_x,q.ground_y,b.x,b.y))
    delta=np.radians(az-q.from_course.to_numpy())
    q['km']=dist*.001
    q['timing_sec']=dist*np.cos(delta)/(k*KTS)
    q['across']=np.sin(delta)*q.km
    q.to_csv(D/'timing.csv',index=False,float_format='%.10g')
    print(q[['from_t','from_speed','ground_x','ground_y','km','across','timing_sec']].round(4).to_string(index=False))
if __name__=='__main__':check();timing()
