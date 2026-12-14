"""Check a chosen non-unique path without mixing its virtual cruise extension into actual time-19 states."""
from tune import *
def kin_df(k,leg):
    t,x,y,b,v,h,w=[d[:,0] for d in k]
    a=pd.DataFrame(dict(seconds=T1+t,lon=x,lat=y,track=b%360,speed_ms=v,height_m=h,sink_ms=w,part=leg))
    a['utc']=a.seconds.map(sat.utc)
    return a
def write():
    roots=pd.read_csv(P70/'roots.csv')
    q=roots[(roots.family==0)&(roots.step==20)].copy().reset_index(drop=True)
    assert len(q)==1 and q.id.iloc[0]==9
    w=q.iloc[0]
    p,h,_=template();p=p.copy();p['mach']+=w.delta
    S0,M0,u=r.unpack(p,h)
    raw,x,z,t,state=cr.calc(S0,M0,h,u,jobs=1,step=20.,turnstep=2.25,detail=True)
    assert abs(raw.iloc[0].score-w.prior_score)<.001
    va=bridge69(q,step=.25)
    fin=join(data().iloc[[9]],shaped,n=480)
    vb=path(fin,shaped,.25)
    a,b=kin_df(va,'powered'),kin_df(vb,'unpowered')
    assert np.allclose(a.iloc[-1,:7].to_numpy(float),b.iloc[0,:7].to_numpy(float),atol=1.e-6,rtol=0)
    p11=state[0,5]
    assert G.inv(p11[0],p11[1],a.lon.iloc[0],a.lat.iloc[0])[2]<.01
    assert abs(p11[7]-a.speed_ms.iloc[0])<.001
    assert abs(p11[9]*1000-a.height_m.iloc[0])<.001
    assert G.inv(w.x,w.y,b.lon.iloc[-1],b.lat.iloc[-1])[2]<.001
    history=pd.concat([a.iloc[:-1],b],ignore_index=True)
    assert (np.diff(history.seconds)>0).all()
    history.to_csv(P70/'example.csv.gz',index=False,float_format='%.10f',compression={'method':'gzip','mtime':0})
    rows=[]
    for j,stamp in enumerate(cr.TS[:-1]):
        x0,y0,d,u0,v0,_,_,v,_,alt=state[0,j,:10]
        bt,bf=sat.link(stamp,x0,y0,alt,u0,v0)
        rows.append(dict(time=sat.utc(stamp),lon=x0,lat=y0,km=alt,az=np.degrees(np.arctan2(u0,v0))%360,kt=v/co.KTS,
                bto=bt,obs_bt=cr.BT[j] if j!=4 else np.nan,bfo=bf,obs_bf=cr.BF[j]))
    for stamp,req,hz in [(T1,18400.,182.),(T2,18380.,-2.)]:
        r0=history.iloc[np.argmin(abs(history.seconds-stamp))]
        assert abs(r0.seconds-stamp)<1.e-7
        east,north=co.uv(r0.speed_ms/co.KTS,r0.track)
        bt,bf=sat.link(stamp,r0.lon,r0.lat,r0.height_m*.001,east,north,vz=-r0.sink_ms)
        assert abs(bf-hz)<.0001 and abs(bt-req)<20
        rows.append(dict(time=sat.utc(stamp),lon=r0.lon,lat=r0.lat,km=r0.height_m*.001,az=r0.track,kt=r0.speed_ms/co.KTS,
                 bto=bt,obs_bt=req,bfo=bf,obs_bf=hz))
    out=pd.DataFrame(rows)
    out['dt']=out.bto-out.obs_bt;out['df']=out.bfo-out.obs_bf
    out.to_csv(P70/'messages.csv',index=False,float_format='%.8f')
    print(out[['time','lon','lat','az','kt','km','dt','df']].round(3).to_string(index=False))
    print(history.iloc[[-1]].to_string(index=False))
    k=loads(vb)
    a1=table(fin,k)
    k0=loads(va)
    tx=(k0['clean']-k0['cd'])*k0['q']*WING/1000.
    print('bridge thrust',tx.min(),tx.max(),'over',w.over)
    print(a1[['cd_high','short_low','short_high','cl_high','mach_high','n_high','n_low','w2','w3','mean_fpm','turn']].round(6).to_string(index=False))
    for key,tab in [('coast',k),('bridge',k0)]:
        if key=='bridge':tab['thrust_kN']=tx
        pd.DataFrame({s:v[:,0] for s,v in tab.items()}).to_csv(P70/(key+'.csv.gz'),index=False,float_format='%.9f',
                               compression={'method':'gzip','mtime':0})
if __name__=='__main__':write()
