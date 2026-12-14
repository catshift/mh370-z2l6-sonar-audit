"""Allow left/right asymmetry in the 214 s turn. Quantify timing and bank required by the drawing."""
from curves import *
def bend(i0,i1,h0,h1,m0,m1,ramp,skew,t):
    v=t/(i1-i0)
    # Integral of trapezoidal rate; warp by a smooth map with derivative [1-skew,1+skew].
    length=i1-i0
    u=(t-np.minimum(t,ramp)+.5*np.minimum(t,ramp)**2/ramp-.5*np.maximum(t-length+ramp,0.)**2/ramp)/(length-ramp)
    f=u+skew*u*(1-u)
    h=h0+(h1-h0)*f
    mach=m0+(m1-m0)*v
    rate=(h1-h0)*np.minimum(1.,np.minimum(t,length-t)/ramp)/(length-ramp)*(1+skew*(1-2*u))
    return h,mach,rate
def solve():
    g=pd.read_csv(DIR/'geometry.csv').query("reading!='uncorrected'").reset_index(drop=True)
    p=np.stack([geometry(z.fl)[z.reading] for z in g.itertuples()])
    az0,gs0,az1,gs1,fl=[g[k].to_numpy() for k in ['nw','knots','south','gs','fl']]
    ini=state(A,p[:,2,:],az0,gs0,fl)
    out=state(B,p[:,3,:],az1,gs1,fl)
    ha,hb=heading(ini),heading(out)
    def cur(i,z,steps=80,detail=False):
        r,k=z.T
        points=np.linspace(A,B,steps+1)
        if detail:
            points=np.unique(np.r_[points,CALL.seconds[CALL.seconds<B]])
        m0=ini[i,5];m1=out[i,5]
        hd,mm,rates=bend(A,B,ha[i,None],hb[i,None],m0[:,None],m1[:,None],r[:,None],k[:,None],points-A)
        v=[pr.leg(t,hd[:,j],mm[:,j],fl[i],'heading',turn=hd[:,j+1]-hd[:,j],speed2=mm[:,j+1])
           for j,t in enumerate(points[1:])]
        if detail:v+=[pr.leg(t,az1[i],-gs1[i],fl[i]) for t in CALL.seconds[CALL.seconds>=B]]
        a=pr.run(A,*p[i,2].T,v,1.2,jobs=5)
        if not detail:return (a[:,-1,:2]-p[i,3])*110.
        mid=np.argmin(abs(hd-(ha[i]+hb[i])[:,None]/2),axis=1)
        tb=len(points)-2
        phi=angular_bank(rates[:,1:],1.,a[:,:tb+1,8])
        ts=CALL.seconds.to_numpy()
        tt=np.r_[points[1:],ts[ts>=B]]
        z=a[:,np.searchsorted(tt,ts)]
        _,bf=n.link(ts,z[:,:,0],z[:,:,1],z[:,:,9],z[:,:,3],z[:,:,4])
        return dict(ramp=r,skew=k,miss_km=km(a[:,tb,:2],p[i,3]),half_s=points[mid]-A,
            bank_max=phi.max(1),bank_q1=phi[:,steps//4],bank_q3=phi[:,steps*3//4],
            call_mean=bf.mean(1),call_bias=bf.mean(1)-n.BC,call_range=np.ptp(bf,axis=1),
            late_minus_initial=bf[:,40:].mean(1)-bf[:,:40].mean(1))
    z,sc,w=optimize(cur,np.tile([26.,.4],(len(g),1)),[(.5,95.),(-.85,.85)],[.002,.0001],20)
    f=cur(np.arange(len(z)),z,428,True)
    q=g[['fl','reading','nw','knots','south','gs']].assign(**f)
    write(q,'asym.csv')
    print(q.query("fl in [300,380]").round(3).to_string(index=False))
if __name__=='__main__':solve()
