"""Compare daily NOAA OISST with the Leroy/Blamart isotope sequence, anchored to modeled events."""
from reunion import *
from functools import lru_cache
sys.path.insert(0,str(HOME.parent/'phase4'))
from sst import SST
import chronology as c
@lru_cache(None)
def models_of_age():
    series=pd.read_csv(c.CACHE/'Isotope_day_interpolate.csv')
    anchor=pd.read_csv(c.CACHE/'Isotope_day2.csv').dropna()
    days=anchor['days2-25'].to_numpy(dtype=int)
    assert len(days)==49 and len(series)==155
    out=[('archive155',np.arange(154,-1,-1,dtype=float),series.temp.to_numpy()),
         ('archive49',154-days,anchor.temp.to_numpy())]
    for tag,w,delta in c.profiles():
        if tag=='G2':continue
        for kind in (['S9','linear45','empirical','linear154','fast'] if tag=='G1' else ['S9','empirical']):
            ages=c.age(w,kind)
            out.append((tag+'_'+kind,ages[-1]-ages,c.eq2(delta)))
    return out
def sample(when,h,meta,lag):
    t=when[:,None]-lag[None,:]
    q=t-258-T0
    assert q.min()>=0
    # Interpolate to the last partial day using the exact stop coordinates from the kernel.
    j=np.arange(len(h))[:,None]
    i0=np.minimum(np.floor(q).astype(int),h.shape[1]-1)
    i1=np.minimum(i0+1,h.shape[1]-1)
    left=h[j,i0];right=h[j,i1]
    last=(~np.isfinite(right[:,:,0]))|(i0==i1)
    end=meta[:,None,5]-258-T0
    right=np.where(last[:,:,None],meta[:,None,3:5],right)
    u=(q-i0)/np.maximum(1.e-6,np.where(last,end-i0,1.))
    # A stop can happen exactly at one of the daily samples. Replace missing left positions then.
    edge=(~np.isfinite(left[:,:,0]))&(abs(q-end)<1.e-6)
    left=np.where(edge[:,:,None],meta[:,None,3:5],left)
    assert np.nanmin(u)>-1.e-5 and np.nanmax(u)<1.00001 and np.isfinite(left).all()
    at=left+(right-left)*u[:,:,None]
    return t,at[:,:,0],at[:,:,1]
def evaluate(sea,meta,h,when,ids,detail=False):
    q=ids.copy()
    for key,lag,ref in models_of_age():
        if not detail and key not in ('archive155','archive49','G1_S9','G1_empirical','G3_empirical','G4_empirical'):continue
        t,x,y=sample(when,h,meta,lag)
        s=sea(np.minimum(t,508.),y,x)
        diff=s-ref[None,:]
        q[key]=np.sqrt(np.mean(diff**2,axis=1))
        if detail or key=='archive155':
            q[key+'_shape']=np.std(diff,axis=1)
            q[key+'_bias']=np.mean(diff,axis=1)
            q[key+'_swing']=s[:,-1]-s[:,0]
        if key=='archive155':
            q['start_x']=x[:,0];q['start_y']=y[:,0];q['temp0']=s[:,0];q['temp1']=s[:,-1]
            q['sample_x']=x[:,-1];q['sample_y']=y[:,-1]
            q['unusable_days']=np.isnan(s).sum(axis=1)
    return q
def shore_stats(s,tag):
    stop=s[:,5]
    q=pd.DataFrame(dict(key=s[:,0].astype('i8'),xstart=s[:,1],ystart=s[:,2],x=s[:,3],y=s[:,4],end_day=stop,
                       code=s[:,6].astype(int),km=hav(s[:,3],s[:,4],*NOMINAL),tag=tag))
    q['lag']=TEND-stop
    return q
def one(sea,p,folder):
    a=np.load(folder/f'{p.model}_{p.south:.2f}.npz')
    m=a['meta'];h=a['history']
    assert len(m)==len(h) and h.shape[1:]==(251,2) and sum(m[:,6]==4)==p.land
    coast=shore_stats(m[m[:,6]==4],'ground')
    rec=[]
    for tag in ['shore','pass']:
        # Last 80-day coast arrivals have a complete time span in the phase 4 SST file.
        if tag=='shore':cond=(m[:,6]==4)&(m[:,5]>=TEND-80)
        else:cond=m[:,12]>=TEND-20
        if not cond.any():continue
        z=m[cond];history=h[cond]
        q=shore_stats(z,tag)
        when=z[:,5].copy()
        if tag=='pass':
            clock=np.arange(h.shape[1])+258+T0
            md=hav(history[:,:,0],history[:,:,1],*NOMINAL)
            md[(clock<TEND-20)[None,:]|(~np.isfinite(md))]=np.inf
            final=np.where((z[:,5]>=TEND-20)&(z[:,6]>=0),q.km,np.inf)
            sel=np.min(md,axis=1)<final
            when[sel]=clock[np.argmin(md,axis=1)[sel]]
            q['km']=np.minimum(md.min(axis=1),final)
            assert (q.km<=150.001).all()
            assert sum(q.km<=50)==p.near50_20 and len(q)==p.near150_20
        else:assert (q.lag<=20).sum()==p.land20
        q['sample_day']=when
        q=evaluate(sea,z,history,when,q,tag=='shore')
        rec.append(q)
    return coast,rec
def report(all_rows):
    df=all_rows
    out=[]
    for tag in ('shore','pass'):
        for days in ([7,20,80] if tag=='shore' else [20]):
            for r in ([15,25,150] if tag=='shore' else [25,50,150]):
                q=df[(df.tag==tag)&(df.sample_day>=TEND-days)&(df.km<=r)]
                for key,_,_ in models_of_age():
                    ok=q[key].dropna()
                    if len(ok)==0:continue
                    out.append(dict(tag=tag,days=days,r=r,ref=key,all=len(q),valid=len(ok),
                        n_lt1=(ok<1).sum(),n_lt15=(ok<1.5).sum(),min=ok.min(),median=ok.median(),
                        n_joint=((q[key]<1)&(q.archive155<1)&(q.archive49<1)).sum()))
    return pd.DataFrame(out)
def main(tag):
    sea=SST()
    root=CACHE/f'run_{tag}'
    dates=pd.read_csv(HOME/f'reunion_{tag}.csv')
    coast=[];all_rows=[]
    for p in dates.itertuples():
        land,sections=one(sea,p,root)
        for q in [land]+sections:
            q['model']=p.model;q['south']=p.south
        coast.append(land);all_rows+=sections
    landed=pd.concat(coast,ignore_index=True)
    df=pd.concat(all_rows,ignore_index=True)
    assert len(landed)==dates.land.sum()
    assert len(df.query('tag=="shore" and lag<=20 and km<=15'))==dates.ref15_20.sum()
    fmt=dict(index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    landed.to_csv(HOME/f'ground_{tag}.csv.gz',**fmt)
    df.to_csv(HOME/f'shell_{tag}.csv.gz',**fmt)
    summary=report(df)
    summary.to_csv(HOME/f'thermal_{tag}.csv',index=False,float_format='%.6f')
    print(summary.query("ref in ['archive155','archive49']").round(3).to_string(index=False))
    print(df.query('tag=="shore" and lag<=20').nsmallest(8,'archive155')[['model','south','key','x','y','lag','km','archive155','archive49','G1_S9','G1_empirical']].round(3).to_string(index=False))
    return df
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else 'main')
