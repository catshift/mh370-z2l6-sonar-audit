"""Interpret chart geometry on WGS84. All events at UTC offsets after 18:00 on 2014-03-07."""
from pathlib import Path
import sys
DIR=Path(__file__).resolve().parent
sys.path.insert(0,str(DIR.parent/'phase19'))
import overpass as op
import north as n
import propagate as pr
import orbit as orb
import numpy as np
import pandas as pd
from scipy.optimize import root
K=pr.KTS
RAD=np.pi/180.
G=pr.GEOD
R0,O,A,B,U=n.T0,1468.,2199.,2413.,3337.18
POINTS=['radar','offset','start','end','light']
EPOCHS=np.array([R0,O,A,B,U])
D=pd.read_csv(orb.HOME/'route.csv').drop_duplicates('label').set_index('label')
MAP=D.loc[POINTS,['plate_x','plate_y']].to_numpy().copy()
MAP[-1]=orb.L0
CALL=n.BURSTS.query("channel=='C' and 2395<seconds<2460")
assert len(CALL)==51
def write(df,filename,fmt='%.10g'):
    k=dict(compression=dict(method='gzip',mtime=0)) if filename.endswith('.gz') else {}
    df.to_csv(DIR/filename,index=False,float_format=fmt,**k)
def at(t,x,y,fl):
    return pr.run(t,x,y,[pr.leg(t,180.,.8,fl)],jobs=1)[:,0]
def airborne(p,fl,epoch):
    px,py=p
    dt=float(op.scan(px,py))
    sat=op.rv(dt)[:3]
    x,y=p
    for i in range(4):
        h=at(epoch,x,y,fl)[0,9]
        x,y=orb.point(p,sat,h)
    return np.array([x,y])
def km(a,b):
    return np.array(G.inv(*np.broadcast_arrays(*np.moveaxis(np.array(a),-1,0),*np.moveaxis(np.array(b),-1,0)))[2])*.001
def basic(p):
    az,_,dist=G.inv(*p[:-1].T,*p[1:].T)
    return az%360.,dist*.001
def geometry(fl):
    air=np.array([airborne(p,fl,t) for p,t in zip(MAP,EPOCHS)])
    return dict(uncorrected=MAP.copy(),literal=np.vstack([MAP[:-1],air[-1]]),
                translate=MAP+(air[-1]-MAP[-1]),project=air)
def constant(a,b,t0,t1,fl):
    az,_,d=G.inv(*a,*b)
    def dest(ak):
        return pr.run(t0,*a,[pr.leg(t1,ak[0],-ak[1],fl)],step=8.,jobs=1)[0,0]
    def err(ak):return dest(ak)[:2]-b
    r=root(err,[az%360,d/(t1-t0)/K])
    assert km(dest(r.x)[:2],b)<.000001
    return r.x
def checkpoints():
    out=[];details=[]
    for fl in [250.,300.,320.,350.,370.,380.,390.,410.]:
        for name,p in geometry(fl).items():
            az,dd=basic(p)
            kurs,speed=constant(p[1],p[2],O,A,fl)
            head,sgs=constant(p[3],p[4],B,U,fl)
            z=pr.run(O,*p[1],[pr.leg(t,kurs,-speed,fl) for t in [*n.TR,A]],step=8.,jobs=1)[0]
            t,bfo=n.link(n.TR,z[:-1,0],z[:-1,1],z[:-1,9],z[:-1,3],z[:-1,4])
            dt=t-n.ET;df=bfo-n.EF
            x=pr.run(B,*p[3],[pr.leg(t,head,-sgs,fl) for t in [B,U]],step=8.,jobs=1)[0]
            v=pr.run(B,*p[3],[pr.leg(U,186.,-sgs,fl)],step=8.,jobs=1)[0,0]
            d186=km(v[:2],p[-1])
            group=np.array([dt[0],dt[1],dt[2:5].mean(),dt[[5,7]].mean()])
            score=np.sum((group/n.ST[[0,1,2,5]])**2)
            u=dict(fl=fl,reading=name,radar_km=km(p[0],n.REF['GA_line']),
                   **{'dist_'+k:km(p[0],r) for k,r in n.REF.items()},start_min=dd[0]*1000/K/(O-R0),
                   start_course=az[0],nw=kurs,knots=speed,mach0=z[0,5],mach1=z[-1,5],chord_az=az[2],
                   chord_min=dd[2]*1000/K/(B-A),south=head,gs=sgs,start_mach=x[0,5],last_mach=x[1,5],
                   heading=(np.degrees(np.arctan2(x[0,3]-x[0,10],x[0,4]-x[0,11]))%360.),
                   miss_186=d186,dt0=group[0],dt1=group[1],dt2=group[2],dt3=group[3],
                   dtT=dt[6],df3=df[[5,7]].mean(),score_t=score,final_x=p[-1,0],final_y=p[-1,1])
            out.append(u)
            for j,r in n.LOG.iterrows():
                details.append(dict(fl=fl,reading=name,label=r.label,time=r.utc,x=z[j,0],y=z[j,1],h=z[j,9],
                     calculated=t[j],observed=n.ET[j],dt=dt[j],bfo=bfo[j],df=df[j]))
    q=pd.DataFrame(out)
    print(q[q.fl.isin([300,380])]['fl reading radar_km start_min nw knots mach0 chord_min south gs start_mach heading miss_186 dt0 dt1 dt2 dt3 dtT df3 score_t'.split()].round(3).to_string(index=False))
    return q,pd.DataFrame(details)
if __name__=='__main__':
    a,b=checkpoints()
    write(a,'geometry.csv')
    write(b,'observations.csv')
