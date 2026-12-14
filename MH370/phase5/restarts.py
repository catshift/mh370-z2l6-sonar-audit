"""Restart at observed positions to localize drift errors. Observed starts are used only in this validation."""
from buoy_validation import *
from coasts import read
from pathlib import Path
def trajectory(tag,n=4000):
    engine=Engine(tag)
    a=data()
    rows=[]
    for uid in ([133652] if tag=='maur' else [109201,101656] if tag in ('pemba','pilot','first') else [109201,101656,133652]):
        u=a[a[:,0]==uid][-121:]
        t,x,y=u[:,1:4].T
        assert t[-1]-t[0]==30. and (u[:,5]==0).all()
        island=5 if uid==133652 else 6
        for days in [30,27,24,21,18,15,12,10,7,5,3,1]:
            i=(30-days)*4
            for model in ['current','wind012','stokes','stokes05']:
                p=params(np.full(n,x[i]),y[i],t[i],model,K=300.)
                z,h=engine.positions(p,days,stride=1,seed=14092015)
                ex,ey=z[:,:2].T;code=z[:,3]
                km=hav(ex,ey,x[-1],y[-1])
                close=hav(h[:,:,0],h[:,:,1],x[-1],y[-1])
                nearest=np.minimum(km,np.nanmin(close,axis=0))
                er=hav(h[:,:,0],h[:,:,1],x[i:,None],y[i:,None])
                rows.append(dict(id=uid,model=model,days=days,lon=x[i],lat=y[i],n=n,center=hav(np.median(ex),np.median(ey),x[-1],y[-1]),
                                 min_km=km.min(),median_km=np.median(km),madagascar=(code==3).mean(),island=(code==island).mean(),
                                 touch50=((code>0)&(km<=50)).mean(),touch150=((code>0)&(km<=150)).mean(),
                                 exit=(code<0).mean(),ground=(code>0).mean(),near50=(nearest<=50).mean(),near150=(nearest<=150).mean(),
                                 err1=np.nanmedian(er[min(len(er)-1,4)]),gt_error100in3=np.nanmean(np.nanmax(er[:13],axis=0)>100)))
    q=pd.DataFrame(rows)
    q.to_csv(HOME/f'restarts_{tag}.csv',index=False,float_format='%.6f')
    old=pd.read_csv(HOME/f'island_cases_{tag}.csv').query('coast==100 and buffer==0 and step==.25 and capture==1')
    both=q.query('days==30').merge(old,on=['id','model'])
    for col in ('median_km','island','madagascar','touch150'):
        assert len(old)==len(both) and np.allclose(both[col+'_x'],both[col+'_y'],atol=.000001)
    return q
def main():
    for tag in sys.argv[1:]:
        q=trajectory(tag)
        print(tag,q.query('model=="stokes" and days in [30,24,18,10,5,1]')[['id','days','lon','lat','median_km','madagascar','island','touch150','near150']].round(3).to_string(index=False))
if __name__=='__main__':main()
