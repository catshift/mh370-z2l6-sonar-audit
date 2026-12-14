"""A powered cubic bridge ending at the start of the phase 68 variable-speed turn."""
from pathlib import Path
import sys
P69=Path(__file__).resolve().parent
sys.path.insert(0,str(P69.parent/'phase68'))
from test68 import *
from scipy.interpolate import CubicHermiteSpline
DUR=T1-120-T
def candidates():
    a=pd.read_csv(P68/'trials.csv.gz').query("config=='shaped'").reset_index(drop=True)
    d=pd.read_csv(P69/'replay.csv.gz')
    b=d[(d.score<=10)&d.y.between(-38.5,-35)&d.km.between(11.692,12.692)&(abs(d.dt)<=29)&
                (abs(d.df)<=7)&(abs(d.kt-shape_start())<=40)&(d.flag==0)].reset_index(drop=True)
    w=G.inv(*[x.ravel() for x in np.broadcast_arrays(a.x11.to_numpy()[:,None],a.y11.to_numpy()[:,None],
              b.x.to_numpy(),b.y.to_numpy())])[2].reshape(len(a),-1)
    i,j=np.where(w<=30000.)
    x,y,az=preleg({k:a[k].values for k in a.columns},shaped,a.turn.to_numpy(),480,True)[2]
    a['x0']=x[0];a['y0']=y[0];a['b0']=az[0]%360
    q=a.iloc[i][['id','x','y','turn','x0','y0','b0','both','x11','y11','a11']].reset_index(drop=True)
    for key in ['x','y','hdg','kt','km','dt','df','case','score','slack']:q['old_'+key]=b[key].to_numpy()[j]
    q['d_km']=w[i,j]*.001
    return q
def shape_start():return shaped.start/co.KTS
def speeds(y,v,hdg):
    u,b=scales67(y)
    d=np.deg2rad(hdg)
    return np.stack([v*np.sin(d)/(u*np.cos(np.deg2rad(y))*sat.R),v*np.cos(d)/(b*sat.R),np.zeros_like(y)])
def bridge69(a,step=3.):
    s=np.linspace(0.,DUR,int(np.ceil(DUR/step))+1)
    b=np.stack([a.old_x,a.old_y,a.old_km*1000])
    e=np.stack([a.x0,a.y0,np.repeat(shaped.h0,len(a))])
    v1=speeds(a.old_y.values,a.old_kt.values*co.KTS,a.old_hdg.values)
    v2=speeds(a.y0.values,shaped.start,a.b0.values)
    curve=CubicHermiteSpline([0.,DUR],np.stack([b,e]),np.stack([v1,v2]))
    x,y,h=curve(s).transpose(1,0,2)
    dx,dy,dh=curve(s,1).transpose(1,0,2)
    N,M=scales67(y)
    east=dx*N*sat.R*np.cos(y*sat.R);north=dy*M*sat.R
    v=np.hypot(east,north)
    az=np.rad2deg(np.arctan2(east,north))%360
    assert np.max(abs(az[0]-a.old_hdg))<.000001 and np.max(abs(az[-1]-a.b0))<.000001
    assert np.max(abs(v[0]/co.KTS-a.old_kt))<.000001 and np.max(abs(v[-1]-shaped.start))<.000001
    assert np.max(abs(h[-1]-shaped.h0))<.00001
    bt,bf=sat.link(T,x[0],y[0],h[0]*.001,east[0],north[0])
    assert np.max(abs(bt-18040.-a.old_dt))<.001 and np.max(abs(bf-252.-a.old_df))<.001
    t=np.broadcast_to(s[:,None]-DUR-120.,x.shape)
    return t,x,y,az,v,h,-dh
def test(a,step=3.,record=False):
    kine=bridge69(a,step)
    k=loads(kine,subsonic=False)
    thrust=(k['clean']-k['cd'])*k['q']*WING/1000
    mov=np.rad2deg(np.diff(np.unwrap(np.deg2rad(kine[3]),axis=0),axis=0))
    z=a.copy()
    z['mach']=k['mach'].max(0);z['cas']=k['cas'].max(0);z['lift']=k['n'].max(0)
    z['kt']=kine[4].max(0)/co.KTS
    z['min_kt']=kine[4].min(0)/co.KTS
    z['low']=thrust.min(0);z['high']=thrust.max(0);z['average']=thrust.mean(0)
    z['max_sink']=kine[6].max(0)
    z['turn_sum']=abs(mov).sum(0);z['max_rate']=(abs(mov)/k['dt']).max(0)
    z['ok']=(z.mach<=.89)&(z.cas<=330)&(z.lift<=1.3)&(z.kt<=500.)
    if record:
        k['thrust']=thrust
        return z,k
    return z
def run():
    d=candidates()
    print('pairs',len(d),d.id.nunique(),flush=True)
    q=pd.concat([test(d.iloc[j:j+200]) for j in range(0,len(d),200)],ignore_index=True)
    q.to_csv(P69/'profiles.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    rows=[]
    for score in [6.,8.,10.]:
        for cap in [100,120,140,160,180,200,999]:
            raw=q[(q.old_score<=score)&q.ok]
            a=raw[(raw.high<=cap)&(raw.low>=0)]
            rows.append(dict(score=score,cap_kN=cap,pass_speed=len(raw),targets=raw.id.nunique(),paths=len(a),
                covered=a.id.nunique(),parents=a.old_case.nunique(),low=a.high.min(),med=a.high.median(),max_sweep=a.turn_sum.max()))
    f=pd.DataFrame(rows);f.to_csv(P69/'thrust.csv',index=False,float_format='%.8f')
    print(f.query("score==10").round(2).to_string(index=False),flush=True)
    b=q[q.ok&(q.low>=0)].sort_values(['high','old_score']).drop_duplicates('id')
    if not b.empty:
        a=pd.concat([test(b.iloc[j:j+30],.25) for j in range(0,len(b),30)])
        a.to_csv(P69/'refined.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
        print(a[['id','x','y','old_case','old_score','turn_sum','high','low','mach']].head(3).round(3).to_string(index=False))
        print(len(b),a.ok.sum(),'difference',abs(a.high-b.high).max())
if __name__=='__main__':run()
