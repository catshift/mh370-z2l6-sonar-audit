"""Along-track comparison of sea levels. Remove a separate offset on each pass."""
from exchange import *
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.distance import cdist
BRANS=['15','16','20','23']
NAMES=['B'+i for i in BRANS]+['DM','NRT']
def imos_height(mode):
    yy=[];tt=[]
    for d in range(-1,18):
        with Dataset(imos.nc(mode,d)) as f:
            v=f.variables;xx=v['LONGITUDE'][:].filled(np.nan);y=v['LATITUDE'][:].filled(np.nan)
            i=(xx>=85)&(xx<=99);j=(y>=-41)&(y<=-30)
            z=[]
            for key in ['GSLA','GSL']:
                a=v[key][0,j,i]
                if np.ma.getmaskarray(a).any():assert mode=='DM' and v[key]._FillValue==0
                z.append(a.filled(0.))
            yy.append(np.stack(z,axis=-1));tt+=list(time_axis(v['TIME']))
    h=np.stack(yy)
    m=h[:,:,:,1]-h[:,:,:,0]
    assert np.max(np.std(m,axis=0))<.003
    return RegularGridInterpolator((np.array(tt),y[j],xx[i]),h)
def heights():
    q=pd.read_csv(ROOT/'radar_obs.csv.gz').query('window and ok').copy()
    t=q[['day','lat','lon']].values
    for k in ['DM','NRT']:
        h=imos_height(k)(t)
        q[k]=h[:,0];q[k+'_mean']=h[:,1]-h[:,0]
    for ver in BRANS:
        with Dataset(legacy.path(ver,'eta_t')) as f:
            v=f.variables;z=v['eta_t']
            dt,dy,dx=z.dimensions
            time=time_axis(v[dt]);y=v[dy][:].filled(np.nan);x=v[dx][:].filled(np.nan)
            height=RegularGridInterpolator((time,y,x),z[:].filled(np.nan))(t)
            assert np.isfinite(height).all()
            q['B'+ver]=height-q.DM_mean
            q['B'+ver+'_NRT']=height-q.NRT_mean
            q['B'+ver+'_raw']=height
    for name,(x,y) in list(named().items())[:3]:
        q[name+'_km']=hav(q.lon,q.lat,x,y)
    return q
def score(a,b):
    delta=b-a
    bias=np.median(delta)
    x=delta-bias
    return dict(bias=bias,mae=np.mean(abs(x)),rmse=np.mean(x*x)**.5,
            corr=np.corrcoef(a,b)[0,1] if np.std(a)*np.std(b)>1.e-12 else np.nan)
def profile(q,width):
    x,y=ga.xy(q.lon,q.lat)
    d=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
    if width==0:return np.eye(len(q))
    # Around 40 km full width at half maximum for 17 km sigma. Do not bridge long gaps.
    diff=d[:,None]-d[None,:]
    w=np.exp(-.5*(diff/width)**2)
    w[np.abs(diff)>2.5*width]=0.
    return w/w.sum(axis=1)[:,None]
def cross(q,code):
    # Observed velocity normal to path, inferred from total sea-level slope over the nearest ~100 km.
    x,y=ga.xy(q.lon,q.lat);x0,y0=ga.xy(92.8,-35.6)
    d=np.hypot(x-x0,y-y0)
    j=d.argmin()
    dx,dy=x[-1]-x[0],y[-1]-y[0]
    norm=np.hypot(dx,dy)
    if norm<100 or d[j]>170:return []
    ex,ey=dx/norm,dy/norm
    proj=(x-x[j])*ex+(y-y[j])*ey
    scale=9.80665/(2*7.292115e-5*np.sin(np.deg2rad(q.lat.iloc[j])))/1000.
    out=[]
    for span in [35,60,100]:
        sel=abs(proj)<=span
        if sel.sum()<7 or proj[sel].min()>-span*.65 or proj[sel].max()<span*.65:continue
        w=proj[sel]-np.mean(proj[sel])
        denom=np.dot(w,w)
        rec=dict(track=code,sat=q.sat.iloc[0],day=q.day.mean(),distance=d[j],lon=q.lon.iloc[j],lat=q.lat.iloc[j],
                 n=sel.sum(),span=span,normal_e=-ey,normal_n=ex)
        for k in ['ssh']+NAMES:
            # All anomalies are expressed relative to the same DM mean for the central comparison.
            full=(q[k]+q.DM_mean).to_numpy()
            rec[k]=np.dot(w,full[sel])*scale/denom
        rec['obs_NRT']=np.dot(w,(q.ssh+q.NRT_mean).values[sel])*scale/denom
        out.append(rec)
    return out
def main():
    q=heights()
    q.to_csv(ROOT/'levels.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    cols=NAMES+['B'+i+s for s in ('_NRT','_raw') for i in BRANS]
    scores=[];velocity=[]
    for name,s in q.groupby('track'):
        if len(s)<20:continue
        velocity+=cross(s,name)
        for sigma in (0,17,25):
            z=profile(s,sigma)@s[['ssh']+cols].values
            for j,col in enumerate(cols,1):
                scores.append(dict(track=name,sat=s.sat.iloc[0],n=len(s),day=s.day.mean(),model=col,width=sigma,
                  east=s.east1_km.min(),west=s.west1b_km.min(),**score(z[:,0],z[:,j])))
    a=pd.DataFrame(scores);a.to_csv(ROOT/'levels_test.csv',index=False,float_format='%.8f')
    b=pd.DataFrame(velocity);b.to_csv(ROOT/'normal_velocity.csv',index=False,float_format='%.8f')
    print('profiles',a.track.nunique(),flush=True)
    for s in (a,a.query('east<=150'),a.query('day<=7 and east<=250')):
        u=s[s.model.isin(NAMES)&(s.width==17)].groupby('model')
        print(u.agg(n=('mae','size'),mae=('mae','mean'),corr=('corr','mean')).round(4).to_string())
    print(b.query("span==60 and distance<=105").sort_values('day')[['track','distance','day','ssh','obs_NRT',*NAMES]].round(3).to_string(index=False))
if __name__=='__main__':main()
