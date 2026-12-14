"""Necessary upper bound on displacement for a 136 s level offset, with free speed within limits.
Use a box of winds and sound speeds and relax all controls independently to help the aircraft.
"""
from curves import *
def forcing(r):
    p=geometry(r.fl)[r.reading]
    # About 50 km around start; exceeds ~41 km travelled at Mach .90 here, even with wind.
    x,y,t=np.meshgrid(np.arange(95.5,97.251,.125),np.arange(5.875,7.501,.125),[R0,O+25.])
    z=at(t.ravel(),x.ravel(),y.ravel(),r.fl)
    # All interior grid nodes plus boundary interpolation. Pad velocity and curvature approximations separately.
    c=np.sqrt(1.4*287.05287*z[:,12])
    u=z[:,10];v=z[:,11]
    return p,c.min(),c.max(),u.min(),u.max(),v.min(),v.max()
def envelope(nsample=680,df=1.):
    # Dimension of time seconds. Midpoint upper-padded by half a sample on each end of reachable headings.
    normals=np.arange(265,421,df)*RAD
    sn=np.sin(normals);cs=np.cos(normals)
    rows=[]
    for r in pd.read_csv(DIR/'geometry.csv').query("fl in [300,350,380,410] and reading in ['project','literal']").itertuples():
        p,c0,c1,u0,u1,v0,v1=forcing(r)
        lat=(p[0,1]+p[1,1])*.5*RAD
        h=at(R0,*p[0],r.fl)[0,9]*1000.
        e=1.-G.es*np.sin(lat)**2
        xx=(p[1,0]-p[0,0])*RAD*(G.a/e**.5+h)*np.cos(lat)
        yy=(p[1,1]-p[0,1])*RAD*(G.a*(1-G.es)/e**1.5+h)
        w=np.maximum(u0*sn,u1*sn)+np.maximum(v0*cs,v1*cs)
        target=xx*sn+yy*cs
        end=state(O,p[1:2],r.nw,r.knots,r.fl)
        hb=heading(end)[0]*RAD
        for duration,angle,rg,bank in product([O-R0,O-R0+10.,O-R0+25.],[285.,289.03,293.,296.],
                                 [(.8,.85),(.79,.87),(.73,.89)],[15.,20.,25.,30.]):
            if duration!=O-R0 and (bank>25. or angle!=289.03):continue
            h0=heading(state(R0,p[:1],angle,507.8,r.fl))[0]*RAD
            lo=c0*rg[0];hi=c1*rg[1]
            dt=duration/nsample
            # Add 0.002°/s for rotation of local north.
            omega=9.80665*np.tan(bank*RAD)/lo+.002*RAD
            ta=np.arange(1,nsample+1)*dt
            tb=ta[::-1]
            a=np.maximum(h0-omega*ta,hb-omega*tb)
            b=np.minimum(h0+omega*ta,hb+omega*tb)
            assert np.all(a<=b) and omega*duration<2*np.pi-abs(hb-h0)
            # Normal in the reachable sector. Otherwise nearest endpoint modulo 2pi.
            v=normals[:,None]
            best=np.where((v>=a)&(v<=b),1.,np.maximum(np.cos(v-a),np.cos(v-b)))
            # Computing a support bound for one direction does not enforce other directions simultaneously.
            longest=np.maximum(best*hi,best*lo).sum(1)*dt+w*duration
            deficit=(target-longest)*.001
            j=deficit.argmax()
            rows.append(dict(fl=r.fl,reading=r.reading,duration=duration,initial=angle,
               mmin=rg[0],mmax=rg[1],bank=bank,rate=omega/RAD,
               deficit_km=deficit[j],az_deg=normals[j]/RAD,required_km=target[j]*.001,upper_km=longest[j]*.001,
               u0=u0,u1=u1,v0=v0,v1=v1,ha=h0/RAD,hb=hb/RAD))
    return pd.DataFrame(rows)
if __name__=='__main__':
    q=envelope(nsample=300)
    write(q,'bound.csv')
    f=q.query("fl==380 and initial==289.03 and reading=='project'")
    print(f.pivot(index=['duration','mmin','mmax'],columns='bank',values='deficit_km').round(3))
