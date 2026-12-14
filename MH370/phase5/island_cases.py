"""Hindcasts of GDP trajectories near Pemba and Mauritius, testing resolution and beaching rules."""
from strand import *
from datetime import datetime,timezone
from coasts import read,IDs
def run(phase='pilot'):
    assert phase in ['pilot','pemba','maur','full','first']
    m=Engine(phase)
    a=data()
    results=[];errors=[];points=[]
    for uid in [109201,101656,133652]:
        if uid==133652 and phase not in ('full','maur'):continue
        if phase=='maur' and uid!=133652:continue
        u=a[a[:,0]==uid][-121:]
        t,x,y=u[:,1:4].T
        assert t[-1]-t[0]==30. and (u[:,5]==0).all()
        for model in ['current','wind012','stokes','stokes05']:
            p=params(np.full(4000,x[0]),y[0],t[0],model,K=300.)
            det,curve=m.positions(params(x[0],y[0],t[0],model),30,stride=1)
            for d,(xx,yy) in enumerate(curve[:,0]):
                errors.append(dict(id=uid,model=model,lead=d/4,obs_x=x[d],obs_y=y[d],pred_x=xx,pred_y=yy,
                      error=hav(xx,yy,x[d],y[d]),status=int(det[0,3])))
            for k,b,cap,dt in [(100,0,1,.25),(50,0,1,.25),(200,0,1,.25),(100,3,1,.25),
                                (100,0,1,.125),(100,0,.2,.25),(100,0,0,.25)]:
                if k!=int(m.cfg[24]) or b>0 or (k==100 and dt==.125):m.mask(k,b)
                p[:,11]=cap
                z,h=m.positions(p,30,h=dt,stride=round(1/dt),seed=14092015)
                ex,ey=z[:,:2].T;code=z[:,3]
                target=5 if uid==133652 else 6
                km=hav(ex,ey,x[-1],y[-1])
                rec=dict(id=uid,model=model,n=len(z),coast=k,buffer=b,capture=cap,step=dt,center=hav(np.median(ex),np.median(ey),x[-1],y[-1]),
                        min_km=km.min(),median_km=np.median(km),madagascar=(code==3).mean(),island=(code==target).mean(),
                        touch50=((code>0)&(km<=50)).mean(),touch150=((code>0)&(km<=150)).mean(),
                        exit=(code<0).mean(),ground=(code>0).mean(),wet=(code==0).mean())
                results.append(rec)
                if k==100 and b==0 and cap==1 and dt==.25 and model=='stokes':
                    for j in range(0,len(z),40):
                        for lead,(xx,yy) in enumerate(h[:,j]):
                            if not np.isfinite(xx):break
                            points.append([uid,j,lead,xx,yy,code[j]])
    r=pd.DataFrame(results)
    r.to_csv(HOME/f'island_cases_{phase}.csv',index=False,float_format='%.6f')
    pd.DataFrame(errors).to_csv(HOME/f'island_det_{phase}.csv',index=False,float_format='%.6f')
    pd.DataFrame(points,columns=['id','j','lead','x','y','code']).to_csv(HOME/f'island_sample_{phase}.csv.gz',index=False,float_format='%.6f')
    a=r.query("coast==100 and step==.25 and capture==1 and buffer==0")
    print(a[['id','model','center','madagascar','island','touch150','exit']].round(3).to_string(index=False))
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'pilot')
