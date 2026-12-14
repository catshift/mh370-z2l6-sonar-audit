"""Frozen explorations and replays with a smaller time step. Inspect actual force values, not just flags."""
from force68 import *
import json,dataclasses
shaped=Test(config='shaped',v15=209,shape0=.35,v50=194,v90=196,v1=209,v2=206,peak=231,shape=1.35,glide=24)
older=Test(config='higher_drag',v15=207,shape0=.45,v50=188,v90=184,v1=198,v2=193,peak=220,shape=1.4,glide=26,final=145)
linear=Test(config='changed',v15=206,v50=192,v90=196,v1=211,v2=208,peak=230,shape=.95,glide=24)
tests=[Test(),linear,shaped,older,replace(shaped,config='less_drop',glide=14),replace(shaped,config='warming',w1=80,w2=77)]
def repeat(z,d,step=1.,shift=0.,wind=1.):
    a=join(d,z,n=round(120/step))
    kine=path(a,z,step)
    k=loads(kine,shift,wind)
    t=table(a,k);t['config']=z.config;t['step']=step;t['shift']=shift;t['windscale']=wind
    return t,k
def summary(t):
    rows=[]
    for (n,h,dt,s),a in t.groupby(['config','step','shift','windscale']):
        flag=a.ok&a.passive&a.polar&a.ma&a.speed
        rows.append(dict(config=n,step=h,shift=dt,wind=s,count=len(a),time=a.ok.sum(),passive=a.passive.sum(),
                    ld25=a.drag25.sum(),clean=a.polar.sum(),older=(a.older_low>=0).sum(),mach=a.ma.sum(),cas=a.speed.sum(),joint=flag.sum(),
                    score=a.both.max(),t_min=a.fall.min(),t_max=a.fall.max(),sink_min=a.mean_fpm.min(),sink_max=a.mean_fpm.max(),
                    turn_min=a.turn.min(),turn_max=a.turn.max(),max_Cl=a.cl_high.max(),max_Cd=a.cd_high.max(),
                    min_delta=a.short_low.min(),max_delta=a.short_high.max(),min_drag=a.drag_low.min(),min_n=a.n_low.min(),
                    max_n=a.n_high.max(),max_ma=a.mach_high.max(),max_cas=a.cas_high.max()))
    return pd.DataFrame(rows)
def run():
    d=data()
    results=[];details=[]
    (P68/'cases.json').write_text(json.dumps([dataclasses.asdict(z) for z in tests],indent=2)+'\n')
    for z in tests:
        rows=[]
        for i in range(0,len(d),100):
            a,k=repeat(z,d.iloc[i:i+100])
            rows.append(a)
        results.append(pd.concat(rows))
        print(z.config,flush=True)
    base=pd.concat(results,ignore_index=True)
    base.to_csv(P68/'trials.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    for z in [shaped,older]:
        for step,shift,wind in [(.5,0.,1.),(.25,0.,1.),(.125,0.,1.),(.5,-900.,1.),(.5,900.,1.),(.5,0.,0.),(.5,0.,.75),(.5,0.,1.25)]:
            a,k=repeat(z,d.iloc[::18],step,shift,wind)
            results.append(a)
        t=d.iloc[[0,len(d)//2,len(d)-1]]
        a,k=repeat(z,t,.25)
        for j,r in enumerate(a.itertuples()):
            part=pd.DataFrame({b:v[:,j] for b,v in k.items()})
            part['id']=r.id;part['config']=z.config;details.append(part)
    s=summary(pd.concat(results,ignore_index=True))
    s.to_csv(P68/'overview.csv',index=False,float_format='%.8f')
    pd.concat(details,ignore_index=True).to_csv(P68/'history.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    print(s[s.step==1.][['config','time','passive','ld25','clean','older','mach','cas','joint','score','turn_max','max_Cd','min_delta','max_cas']].round(4).to_string(index=False))
    print(s.query("config=='shaped'")[['step','shift','wind','count','joint','min_delta','max_delta','max_cas','min_drag']].round(5).to_string(index=False))
if __name__=='__main__':run()
