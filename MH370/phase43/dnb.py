"""Check for weaker VIIRS concentrations at the reconstructed ship location."""
from clockbound import *
sys.path.insert(0,str(HERE.parent/'phase18'))
import peaks as pk
def estimate():
    track=pd.read_csv(HERE/'passage.csv')
    b,c=track[track.day==7].itertuples()
    d,_,dist=G.inv(b.x,b.y,c.x,c.y)
    limit=track[track.day==7].iloc[-1]
    mean=(pd.Timestamp(limit.earliest)+((pd.Timestamp(limit.latest)-pd.Timestamp(limit.earliest))/2)-BASE).total_seconds()
    x,y,_=G.fwd(b.x,b.y,d,dist*(1-(mean-68137.18)/c.sec))
    return [('fix',c.x,c.y),('linear',x,y)]
def measure():
    rows=[]
    for label,x,y in estimate()+[('target',94.12879,5.36613)]:
        d=pk.read(pk.ID,(x-.38,y-.38,x+.38,y+.38),pk.LAYERS)
        i,j,_=pk.target(d,x,y)
        q=pk.at(d,i,j,75)
        u=pk.unique(q)
        r=km(x,y,u.lon.values,u.lat.values)
        a=km(x,y,q.lon.values,q.lat.values)
        for radius in [2,5,10]:
            obs=u.loc[r<=radius]
            cells=q.loc[a<=radius]
            best=obs.loc[obs.rad.idxmax()]
            pix=cells[cells.rad==best.rad].iloc[0]
            stats=pk.features(q,best.lon,best.lat,3.,10.,km=.45)
            data=dict(label=label,x=x,y=y,r=radius,n=len(obs),frac_valid=cells.valid.mean(),frac_clear=cells.good.mean(),
                      peak_x=best.lon,peak_y=best.lat,km=G.inv(x,y,best.lon,best.lat)[2]/1000,
                      peak=best.rad,clear=pix.good,flag=pix.flag,excess=stats['excess'],snr=stats['snr'],pair=stats['pair'],second=stats['second'])
            rows.append(data)
    v=pd.DataFrame(rows)
    v.to_csv(HERE/'ship_lights.csv',index=False,float_format='%.9f')
    print(v[['label','x','y','r','n','frac_clear','peak','excess','snr','km','clear']].round(4).to_string(index=False))
if __name__=='__main__':measure()
