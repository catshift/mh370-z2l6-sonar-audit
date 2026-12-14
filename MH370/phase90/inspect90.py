"""Evaluate the original phase 17 end prescriptions in the air frame. No aircraft-specific speed limit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'phase68'))
from force68 import *
P=Path(__file__).resolve().parent
R=P.parent
def orig():
    a=pd.read_csv(R/'phase89'/'overlap.csv.gz').reset_index(drop=True)
    assert len(a)==42
    a['trial']=a.index
    g=pd.read_csv(R/'phase17'/'forward_fits.csv.gz').iloc[a.tid].reset_index(drop=True)
    assert (g.trajectory==a.tid).all()
    for key in ['south','gs0019','az0019','km0019']:a[key]=g[key]
    a['lon1']=g.lon
    level=a.level.to_numpy()
    h=np.array([3.048,6.096,9.144,-1.])[level]
    h[level==3]=a.km0019[level==3]
    w1,w2=np.array(co.WARM)[a.warm].T
    e1,e2=np.array(co.ERROR)[a.err].T
    q=co.solution(a.lon1.values,a.south.values,h,a.gs0019.values,a.az0019.values,w1=w1,w2=w2,err1=e1,err2=e2)
    for k in ['x2','s2','h1','h2','kt','b','w1','w2','e1','e2','rate1','rate2','mean_g','bt1','bt2']:a[k]=q[k]
    a['z1']=a.rate1*co.SCALE;a['z2']=a.rate2*co.SCALE
    a['z3']=a.z2+a.mean_g*co.G*5*a.rule
    a['dt']=co.secs(a.h2*1000,a.z2,a.z3,5.)
    return a
def leg(x,y,b,v,h,w,e,start,dt,step):
    q=np.linspace(0,1,int(np.ceil(max(dt)/step))+1)[:,None]
    t=q*dt
    z=w+q*(e-w)
    heights=h-t*(z+w)*.5
    lo,la,back=movevec(x,y,b,t*v)
    velocity=np.broadcast_to(v,t.shape)
    return t+start,lo,la,(back+180)%360,velocity,heights,z
def run(step,a):
    o=a[['trial','id','block','tid','score','slack','level','rule','h1','h2','w1','w2','e1','e2','bt1','bt2','z1','z2','z3','dt']].copy()
    b={k:s.to_numpy() for k,s in a.items()}
    v=b['kt']*co.KTS
    z=np.full_like(v,co.DURATION)
    t1=leg(b['lon1'],-b['south'],b['b'],v,1000*b['h1'],b['z1'],b['z2'],0,z,step)
    t2=leg(b['x2'],-b['s2'],b['b'],v,1000*b['h2'],b['z2'],b['z3'],co.DURATION,np.full_like(v,5.),step)
    t3=leg(t2[1][-1],t2[2][-1],t2[3][-1],v,t2[5][-1],b['z3'],b['z3'],co.DURATION+5.,b['dt']-5.,step)
    # Original solution starts a new geodesic with the old numeric bearing at T2.
    o['jump_deg']=t1[3][-1]-b['b']
    assert o.jump_deg.abs().max()<.01
    assert abs(t1[5][-1]-b['h2']*1000).max()<.001 and abs(t3[5][-1]).max()<1e-5
    o['return_m']=G.inv(t3[1][-1],t3[2][-1],b['x'],b['y'])[2]
    assert o.return_m.max()<.02
    for name,t in zip(['observed','plus5','rest'],[t1,t2,t3]):
        k=loads(t,subsonic=False)
        for tag,arr in dict(positive_J=np.maximum(0,k['work']).sum(0),min_drag=k['drag'].min(0),max_cd=k['cd'].max(0),
                     min_extra=k['short'].min(0),peak_mach=k['mach'].max(0),peak_cas=k['cas'].max(0),
                     max_n=k['n'].max(0),min_n=k['n'].min(0),end_cas=k['cas'][-1],max_q=k['q'].max(0)).items():
            o[name+'_'+tag]=arr
        assert np.isfinite(k['drag']).all()
    return o
def main():
    a=orig()
    s=run(.25,a)
    z=run(.05,a)
    v=z.copy()
    for tag in ['observed','plus5','rest']:
        for k in ['positive_J','min_drag','max_cd','min_extra','peak_mach','peak_cas','max_n','min_n']:
            col=tag+'_'+k
            v[col]=(s[col]-z[col]).abs()
    z.to_csv(P/'forces.csv',index=False,float_format='%.10g')
    print(z[['jump_deg','return_m','z1','z2','z3','dt']].agg(['min','max']).round(4))
    print(z.iloc[:,22:].agg(['min','median','max']).T.round(5))
    print('fail counts',[(n,(z[n+'_min_drag']<0).sum(),(z[n+'_min_extra']<0).sum(),(z[n+'_peak_cas']>330).sum()) for n in ['observed','plus5','rest']])
    print('differences',v.filter(regex='min_drag|peak_cas|max_cd').max().round(6))
if __name__=='__main__':main()
