"""Repeat selected cases at 5 s cruise step and 50 ms terminal step. Evaluate under varying wind."""
from grid90 import *
def details(i,p):
    b,u,bt,bf,_=estimate(i,p,5.,True)
    rows=[]
    for j,t in enumerate(cr.TS[:-1]):
        rows.append(dict(tid=i[0] if isinstance(i,tuple) else i,time=sat.utc(t),lon=u[0,j,0],lat=u[0,j,1],height_m=u[0,j,9]*1000,
             bto=bt[0,j],bfo=bf[0,j],dbt=bt[0,j]-cr.BT[j] if j!=4 else np.nan,dbf=bf[0,j]-cr.BF[j]))
    return b,rows
def review(i,selected,params):
    x,y=site()
    b,rows=details(i,params)
    if isinstance(i,tuple):i=i[0]
    a=conditions(b.rename(columns={'c2':'call2'}).merge(profiles().iloc[[selected]],how='cross'),x,y)
    rec=a.iloc[0]
    hist=history(a,x,y,.05)
    q=[]
    for t0,goal,hz in [(T1,18400.,182.),(T2,18380.,-2.)]:
        j=np.argmin(abs(hist[0]+T1-t0))
        t,lo,la,az,v,h,w=[r[j,0] for r in hist]
        assert abs(t+T1-t0)<1e-7
        u,n=co.uv(v/co.KTS,az)
        bt,bf=sat.link(t0,lo,la,h*.001,u,n,vz=-w)
        assert abs(bf-hz)<1e-6
        rows.append(dict(tid=i,time=sat.utc(t0),lon=lo,lat=la,height_m=h,bto=bt,bfo=bf,dbt=bt-goal,dbf=bf-hz))
    for step in [2.,.5,.1,.05]:
        for scale,shift in [(1.,0.),(.9,0.),(1.1,0.),(1.,-600.),(1.,600.)]:
            if step!=.05 and (shift or scale!=1.):continue
            path=history(a,x,y,step)
            k=loads(path,shift=shift,wind=scale)
            fields={}
            for key in ['n','drag','cd','short','older','cas','mach','cl','q','ld25']:
                fields[key+'_lo']=k[key].min();fields[key+'_hi']=k[key].max()
            ratio=np.maximum(abs(k['lift']),1.e-6)/np.maximum(k['drag'],1.e-6)
            fields['ld_min']=ratio.min()
            fields['turn_abs']=abs(np.diff(np.unwrap(path[3][:,0],period=360))).sum()
            fields['gs_max']=path[4].max()/co.KTS
            q.append(dict(tid=i,step=step,wind=scale,shift=shift,**fields))
    track=pd.DataFrame(dict(tid=i,seconds=T1+hist[0][::5,0],lon=hist[1][::5,0],lat=hist[2][::5,0],az=hist[3][::5,0],
                     v=hist[4][::5,0],h=hist[5][::5,0],sink=hist[6][::5,0]))
    track.loc[len(track)]=[i,T1+hist[0][-1,0]]+[z[-1,0] for z in hist[1:]]
    track=track.drop_duplicates('seconds')
    a['impact']=sat.utc(T2+rec.tf)
    a['tid']=i
    return a,pd.DataFrame(q),pd.DataFrame(rows),track
def run():
    d=[]
    for i,idx,adjusted in [(7161,72,0),(6021,1647,0),(6021,1647,1),(6031,72,1)]:
        params=refit(i) if adjusted else row(i)[2]
        z=review(i,idx,params)
        for b in z:b['adjusted']=adjusted
        d.append(z)
    a,q,t,v=[pd.concat(s,ignore_index=True) for s in zip(*d)]
    print(a[['tid','adjusted','over','revised_score','x0','y0','bt1','bt2','w1','w2','w3','fpm','impact']].round(4).to_string(index=False))
    print(q.query('step==.05 and wind==1 and shift==0')[['tid','adjusted','n_hi','cd_hi','short_lo','short_hi','older_lo','cas_hi','mach_hi','turn_abs','ld_min']].round(5).to_string(index=False))
    print(q.query("step==.05").groupby(['tid','adjusted']).agg({'short_lo':'min','cas_hi':'max','older_lo':'min','n_hi':'max'}))
    for name,f in zip(['chosen','check','packets','trajectory'],[a,q,t,v]):
        args=dict(compression={'method':'gzip','mtime':0}) if name=='trajectory' else {}
        f.to_csv(P/(name+'.csv'+('.gz' if args else '')),index=False,float_format='%.12g',**args)
if __name__=='__main__':run()
