"""Two joined turns and final turn in an ERA5 wind. No posterior weights.
Heading programs are specified in the air frame; bank estimates ignore shear and frame transport.
"""
from trace import *
from fit import optimize
from itertools import product
def course(z):
    return np.degrees(np.arctan2(z[...,3],z[...,4]))%360
def heading(z):
    return np.degrees(np.arctan2(z[...,3]-z[...,10],z[...,4]-z[...,11]))%360
def state(t,p,az,kt,fl):
    return pr.run(t,*p.T,[pr.leg(t,az,-kt,fl)],jobs=4)[:,0]
def legs(t0,t1,lo,hi,m0,m1,fl,roll,steps):
    # Trapezoidal heading rate. Linear ramps of length roll; split at all edges.
    length=t1-t0
    for frac in np.linspace(0.,1.,steps+1):
        t=frac*length
        # Integral of the normalized angular speed, symmetric around 1/2.
        h=(t-np.minimum(t,roll)+.5*np.minimum(t,roll)**2/roll-.5*np.maximum(t-length+roll,0.)**2/roll)/(length-roll)
        z=lo+(hi-lo)*h
        m=m0+(m1-m0)*frac
        if frac>0:yield pr.leg(t0+t,z0,v,fl,'heading',turn=z-z0,speed2=m)
        z0=z;v=m
def angular_bank(da,sec,tas):
    return np.degrees(np.arctan(abs(da)*RAD/sec*tas/9.80665))
def solve():
    rows=[]
    for r in pd.read_csv(DIR/'geometry.csv').itertuples():
        if r.reading=='uncorrected':continue
        p=geometry(r.fl)[r.reading]
        for early,ratio,ramp in product([285.,289.03,293.],[.45,.5,.55],[6.,12.,20.]):
            rows.append((r.fl,r.reading,p,r.nw,r.knots,r.south,r.gs,early,ratio,ramp))
    a=pd.DataFrame(rows,columns='fl reading nodes nw knots south gs incoming ratio ramp'.split())
    fl,w,sp,az,sg,early,f,rr=[a[k].to_numpy() for k in 'fl nw knots south gs incoming ratio ramp'.split()]
    p=np.stack(a.nodes)
    v=state(O,p[:,1],w,sp,fl)
    end=state(A,p[:,2],w,sp,fl)
    south=state(B,p[:,3],az,sg,fl)
    ha=heading(end);hb=heading(south)
    def convert(i,p0,a0,b0):
        return np.column_stack([(a0[:,0]-b0[:,0])*110.,(a0[:,1]-b0[:,1])*110.])
    def side(i,z,detail=False,steps=20):
        hmax,kt=z.T
        start=state(R0,p[i,0],early[i],kt,fl[i])
        mid=R0+(O-R0)*f[i]
        m=start[:,5];m1=v[i,5]
        middle=m+(m1-m)*f[i]
        u=heading(start);u1=heading(v[i])
        l=list(legs(R0,mid,u,hmax,m,middle,fl[i],rr[i],steps))+list(legs(mid,O,hmax,u1,middle,m1,fl[i],rr[i],steps))
        d=pr.run(R0,*p[i,0].T,l,2.,jobs=6,validate=False)
        if detail:
            banks=[angular_bank(hmax-u,mid-R0-rr[i],d[:,:steps,8].max(1)),
                   angular_bank(hmax-u1,O-mid-rr[i],d[:,steps:,8].max(1))]
            return km(d[:,-1,:2],p[i,1]),np.maximum(*banks),m,d
        return convert(i,z,d[:,-1],p[i,1])
    j=np.arange(len(p))
    ps,ss,_=optimize(side,np.tile([360.,505.],(len(p),1)),[(310.,395.),(385.,610.)],[.0001,.001],12)
    off,bank,ma,d=side(j,ps,True,50)
    a['peak_heading']=ps[:,0]
    a['start_gs']=ps[:,1]
    a['start_mach']=ma
    a['end_mach']=v[:,5]
    a['offset_bank']=bank
    a['fit_km']=off
    a['decel_ms2']=(v[:,8]-ma*np.sqrt(1.4*287.05287*d[:,0,12]))/(O-R0)
    a['level_turn_delta']=n.difference(ha-hb)
    a['turn_in_mach']=end[:,5];a['turn_out_mach']=south[:,5]
    a=a.drop(columns=['nodes'])
    write(a,'offset.csv')
    print(a.query('fl==380 and incoming==289.03 and ratio==.5').round(3).to_string(index=False))
    # Main turn with constant pressure level and linear Mach interpolation between the two adjacent legs.
    rows=[]
    select=np.where((f==.5)&(early==289.03)&(rr==12))[0]
    q=[]
    for i,r1,stretch in product(select,[.05,5.,10.,15.,20.,25.,30.,35.,40.,50.,60.],[-10.,0.,10.]):
        e=A-stretch
        q.append((i,r1,e))
    ix,roll,beg=np.array(q).T
    ix=ix.astype(int)
    # Standalone curve starts at the drawn point. Vary duration at fixed wing-level time by 10 s.
    ca=ha[ix];cb=hb[ix];fll=fl[ix];m0=end[ix,5];m1=south[ix,5]
    def curved(steps):
        legs1=list(legs(beg,B,ca,cb,m0,m1,fll,roll,steps))
        z=pr.run(beg,*p[ix,2].T,legs1,2.,jobs=6)
        return z
    z=curved(108)
    check=curved(216)
    err=km(z[:,-1,:2],check[:,-1,:2])
    print('step differences km',np.max(err))
    y=check[:,-1]
    g=a.iloc[ix][['fl','reading','nw','knots','south','gs','turn_in_mach','turn_out_mach']].copy().reset_index(drop=True)
    g['ramp']=roll
    g['duration']=B-beg
    g['bank']=angular_bank(ca-cb,B-beg-roll,check[:,:,8].max(1))
    g['miss_km']=km(y[:,:2],p[ix,3])
    g['east_km']=(y[:,0]-p[ix,3,0])*110.
    g['north_km']=(y[:,1]-p[ix,3,1])*110.6
    g['step_diff']=err
    g['heading_in']=ca;g['heading_out']=cb
    g['flight_time']=B-beg
    # Evaluate the entire first phone call, using local wind with constant geometric vertical speed zero.
    t=CALL.seconds.to_numpy()
    curve=[]
    for tt in t:
        if tt<B:
            l=(tt-beg)/(B-beg)*216.
            j=np.minimum(l.astype(int),215)
            h=np.arange(len(y))
            d=check[h,j-1]+(check[h,j]-check[h,j-1])*(l-j)[:,None]
        else:
            d=pr.run(B,*y[:,:2].T,[pr.leg(tt,az[ix],-sg[ix],fll)],2.,jobs=4)[:,0]
        curve.append(d)
    result=np.stack(curve,axis=1)
    _,bf=n.link(t,result[:,:,0],result[:,:,1],result[:,:,9],result[:,:,3],result[:,:,4])
    g['mean_hz']=bf.mean(1)
    g['bias']=bf.mean(1)-n.BC
    g['span']=np.ptp(bf,axis=1)
    g['shape_rms']=np.mean((bf-CALL.bfo.to_numpy()-g.bias.to_numpy()[:,None])**2,axis=1)**.5
    g['late_minus_initial']=bf[:,40:].mean(1)-bf[:,:40].mean(1)
    g['effective_roll_rate']=g.bank/roll
    write(g,'turn.csv')
    print(g.query('duration==214').sort_values('miss_km').groupby(['fl','reading']).head(1).query('fl==380').round(3).to_string(index=False))
    s=g.query("duration==214 and fl==380 and ramp in [10,20,30]").index.values
    output=pd.concat([pd.DataFrame(dict(reading=g.reading[i],ramp=g.ramp[i],t=t,measured=CALL.bfo.to_numpy(),
        predicted=bf[i],course=course(result[i]),gs=result[i,:,7]/K)) for i in s])
    write(output,'call.csv')
if __name__=='__main__':solve()
