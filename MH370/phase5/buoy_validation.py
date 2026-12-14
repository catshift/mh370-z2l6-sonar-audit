"""Forecast independent positions of known drifters; trajectories ending at a shore are retained."""
from engine import *
from drifters import EPOCH
from datetime import date,timedelta
short=['current','wind005','wind010','wind012','wind015','wind020','stokes05','stokes','stokes15']
def data():
    a=np.load(HOME/'drifters.npz')['obs']
    a[:,[1,4,6]]=(a[:,[1,4,6]]-EPOCH)/86400.
    return a
def tracks(a):
    limits=np.r_[0,np.flatnonzero(np.diff(a[:,0]))+1,len(a)]
    for i,j in zip(limits[:-1],limits[1:]):
        yield a[i:j]
def periods(m):
    return [('early',0,min(511.,m.end))]+([('late',511.,m.end)] if m.end>511 else [])
def get_samples(a,m):
    rows=[]
    for track in tracks(a):
        ids,t,x,y,loss,status,end,cause=track.T
        ok=(x>=29)&(x<=119.9)&(y>=-50)&(y<=-3.2)
        inland=(x>30.)&(x<119.)&(y>-49.)&(y<-4.2)
        for dt in (1,7,30,90,180):
            n=dt*4
            if len(t)<=n:continue
            same=(t[n:]-t[:-n]==dt)&ok[n:]&inland[:-n]&(status[n:]==status[:-n])
            for section,lo,hi in periods(m):
                good=same&(t[:-n]>=lo)&(t[n:]<hi)
                for state in (0,1):
                    cand=good&(status[:-n]==state)
                    if state==0:cand&=(t[:-n]>loss[:-n]+1)
                    else:cand&=(t[n:]<loss[n:]-1)
                    valid=np.flatnonzero(cand)
                    if not len(valid):continue
                    j=valid[0]
                    rows.append(dict(id=int(ids[0]),status=state,days=dt,section=section,t=t[j],x=x[j],y=y[j],xe=x[j+n],ye=y[j+n]))
    return pd.DataFrame(rows)
def forecasts(samples,m):
    out=[]
    for (_,dt),a in samples.groupby(['section','days']):
        q=a.copy()
        x,y,t,xe,ye=[a[k].to_numpy() for k in ('x','y','t','xe','ye')]
        q['static']=hav(x,y,xe,ye)
        for model in short:
            e,_=m.positions(params(x,y,t,model),dt)
            q[model]=hav(e[:,0],e[:,1],xe,ye)
            q['stop_'+model]=e[:,3]
        out.append(q)
    df=pd.concat(out,ignore_index=True)
    df.to_csv(HOME/('buoy_pred_'+m.phase+'.csv.gz'),index=False,float_format='%.6f')
    return df
def summary(df,m):
    rows=[]
    rng=np.random.default_rng(3949)
    for (s,k,dt),b in df.groupby(['section','status','days']):
        ix=rng.integers(len(b),size=(2500,len(b)))
        for model in ['static']+short:
            u=b[model].to_numpy();v=b.current.to_numpy()
            z=v-u
            zq=np.percentile(np.median(z[ix],axis=1),[2.5,97.5])
            v2=b.wind012.to_numpy()-u
            zq2=np.percentile(np.median(v2[ix],axis=1),[2.5,97.5])
            rows.append(dict(section=s,status=k,days=dt,model=model,n=len(b),median=np.median(u),
                        mean=u.mean(),rms=np.mean(u*u)**.5,p90=np.percentile(u,90),
                        median_gain=np.median(z),p025=zq[0],p975=zq[1],win=(z>0).mean(),
                        vs_w12=np.median(v2),vs_w12_lo=zq2[0],vs_w12_hi=zq2[1],
                        land=(b['stop_'+model]>0).sum() if model!='static' else 0,
                        exit=(b['stop_'+model]<0).sum() if model!='static' else 0))
    tab=pd.DataFrame(rows)
    tab.to_csv(HOME/('buoy_summary_'+m.phase+'.csv'),index=False,float_format='%.5f')
    r=tab.query('status==0').pivot(index=['section','days','n'],columns='model',values='median')
    print(r.round(1).to_string(),flush=True)
    print(tab.query("status==0 and model=='stokes'")[['section','days','median_gain','p025','p975','vs_w12','vs_w12_lo','vs_w12_hi']].round(1).to_string(index=False))
def observations(obs,m):
    # Evaluate along measured tracks at segment midpoints, in physical units (m/s).
    a=obs[:-1];b=obs[1:]
    x,y,t=[(a[:,k]+b[:,k])*.5 for k in [2,3,1]]
    keep=(b[:,0]==a[:,0])&(b[:,1]-a[:,1]==.25)&(a[:,5]==b[:,5])&(np.abs(a[:,1]-a[:,4])>1)
    keep&=(b[:,1]<m.end)&(y>-49.)&(y<-4.2)&(x>30)&(x<119)
    x,y,t=x[keep],y[keep],t[keep]
    X=(b[keep,2]-a[keep,2])*np.cos(np.deg2rad(y))
    Y=b[keep,3]-a[keep,3]
    truth=np.c_[X,Y]*111195/21600.
    def field(model):return m.velocity(params(x,y,t,model))
    cur=field('current')
    wind=field(flow(wind=1.,water=0.))
    swell=field(flow(wave=1.,water=0.))
    a0=a[keep]
    ff=pd.DataFrame(dict(id=a0[:,0].astype('int64'),status=a0[:,5].astype(int),
                         section=np.where(t<511,'early','late'),t=t,x=x,y=y))
    def complex_pair(z):return z[:,0]+1j*z[:,1]
    v=complex_pair(truth);c=complex_pair(cur);w=complex_pair(wind);s=complex_pair(swell)
    stats=[]
    for (sec,st),g in ff.groupby(['section','status']):
        # Weight trajectory IDs equally rather than individual 6h observations.
        j=g.index.to_numpy()
        a,b,d,e=v[j],c[j],w[j],s[j]
        wt=1/g.groupby('id').id.transform('size').to_numpy()
        wt=wt/wt.sum()
        def rms(x):return np.sqrt(np.sum(wt*np.abs(x)**2))
        def dot(x,y):return np.sum(wt*np.conj(x)*y)
        residual=a-b
        z1=dot(d,residual)/dot(d,d)
        z2=dot(e,residual)/dot(e,e)
        tag=dict(section=sec,status=st,n=len(j),buoys=g.id.nunique(),rms_truth=rms(a),rms_current=rms(residual),
                 rms_wind012=rms(residual-.012*d),rms_stokes=rms(residual-e),
                 rms_wind010=rms(residual-.010*d),rms_half=rms(residual-.5*e),
                 wind_pct=abs(z1)*100,wind_angle=np.angle(z1,deg=True),stokes_factor=abs(z2),
                 stokes_angle=np.angle(z2,deg=True),wave_wind_rms_ratio=100*rms(e)/rms(d),
                 wave_wind_alignment=(dot(d,e)/(rms(d)*rms(e))).real)
        stats.append(tag)
    q=pd.DataFrame(stats)
    q.to_csv(HOME/f'velocity_{m.phase}.csv',index=False,float_format='%.6f')
    print(q.round(4).to_string(index=False),flush=True)
def run(phase):
    m=Engine(phase)
    a=data()
    q=get_samples(a,m)
    df=forecasts(q,m)
    summary(df,m)
    observations(a,m)
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'pilot')
