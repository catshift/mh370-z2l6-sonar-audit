"""Verify along-pass height gradients on withheld samples and estimate conditional current uncertainty."""
from geostrophy import *
def diagnostics():
    q=pd.read_csv(ROOT/'altimeter_holdout.csv.gz')
    z=q.copy()
    z['mdt']=mean('DM').ev(z.lat,z.lon)
    rows=[]
    for name in ['M32_125_16','SE_65_16','SE_65_9','M32_160_16']:
        pred=np.load(CACHE/'gp'/'all'/(name+'.npy'))
        if name=='M32_125_16':assert np.max(abs(q.pred-pred))<1.e-9
        z['pred']=pred
        for k,g in z[z.valid].groupby('track'):
            if len(g)<5:continue
            g=g.sort_values('day')
            x,y=g.x.to_numpy(),g.y.to_numpy()
            d=np.r_[0.,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
            for span in [55,80,125]:
                for j in range(1,len(g)-1):
                    idx=np.flatnonzero(abs(d-d[j])<=span)
                    if len(idx)<4 or min(d[j]-d[idx[0]],d[idx[-1]]-d[j])<.58*span:continue
                    w=d[idx]-d[idx].mean()
                    row=g.iloc[j]
                    scale=C/np.sin(np.deg2rad(row.lat))/np.dot(w,w)
                    h=g.iloc[idx][['ssh','pred','mdt']].to_numpy()
                    obs,estimated,mdt=(w@h)*scale
                    rows.append(dict(model=name,track=k,sat=row.sat,day=row.day,span=span,lon=row.lon,lat=row.lat,
                           east=row.east_km,n=len(idx),obs=obs+mdt,estimated=estimated+mdt,mdt=mdt,
                           err=abs(estimated-obs),climatology=abs(obs),static=abs(obs+mdt)))
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'gradient_test.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    summary=[]
    for label,r in [('all',a),('near',a[a.east<=150]),('early',a[(a.day<=6)&(a.east<=250)])]:
        for (name,span),z in r.groupby(['model','span']):
            f=z.groupby('track')[['err','climatology','static']].mean()
            summary.append(dict(model=name,span=span,region=label,passes=len(f),slopes=len(z),mae=f.err.mean(),
                     climate=f.climatology.mean(),static=f.static.mean(),wins=(f.err<f.climatology).sum(),
                     pooled_corr=np.corrcoef(z.obs,z.estimated)[0,1]))
    b=pd.DataFrame(summary)
    b.to_csv(ROOT/'gradient_summary.csv',index=False,float_format='%.9f')
    print(b.query('span==80').round(4).to_string(index=False),flush=True)
def uncertainty(kind='all',point_names=None):
    q,config,noise,orbit=model(kind)
    k,L,T=config
    t=q.day.to_numpy()
    c=matrix(q,*config,noise=noise,orbit=orbit)
    f=la.cholesky(c,lower=True,overwrite_a=True,check_finite=False)
    alpha=la.cho_solve((f,True),q.ssh.to_numpy())
    del c
    points=pd.read_csv(ROOT/'targets.csv')
    if point_names is None:point_names=['east1','west1a','west1b','G1887','G1942','G2009','G2136','G2333','G2148','G2143','G2073','G2076','G1819']
    pts=points[points.site.isin(point_names)]
    lon=pts.lon.values;lat=pts.lat.values
    mdt,plane=mean_plane(lon,lat)
    R,DU,DV=radial(q,lon,lat,config)
    J=jac(lon,lat)
    dist=np.hypot(q.x.to_numpy()[None,:]-xy(lon,lat)[0][:,None],q.y.to_numpy()[None,:]-xy(lon,lat)[1][:,None])
    windows={f'D{j:02d}':np.array([float(j)]) for j in range(16)}
    windows.update(first3=np.arange(.125,3,.25),second=np.arange(3.125,8,.25),last=np.arange(8.125,15,.25),
                   mean15=np.arange(.125,15,.25))
    rows=[]
    for label,days in windows.items():
        # Over this time range, always at the same point. Not along a moving trajectory.
        wt=np.exp(-.5*((days[:,None]-t[None,:])/T)**2).mean(axis=0)
        ktt=np.exp(-.5*((days[:,None]-days[None,:])/T)**2).mean()
        du=DU*wt[None];dv=DV*wt[None]
        grad=np.column_stack((du@alpha,dv@alpha))+plane
        velocity=hydro(grad,lat)
        maps=np.zeros((len(lon),2,2))
        maps[:,0,1]=-C/np.sin(np.deg2rad(lat));maps[:,1,0]=-maps[:,0,1]
        assert np.allclose(velocity,np.einsum('abc,ac->ab',maps,grad))
        cross=maps@np.stack((du,dv),axis=1)
        prior=(SIG/L)**2*(1 if k=='SE' else 3)*ktt*(maps@J)@(maps@J).transpose(0,2,1)
        whitened=la.solve_triangular(f,cross.reshape(-1,len(q)).T,lower=True,check_finite=False).T.reshape(len(lon),2,len(q))
        vc=prior-whitened@whitened.transpose(0,2,1)
        assert np.all(np.linalg.eigvalsh(vc)>0.)
        for i,site in enumerate(pts.site):
            u,v=velocity[i];sig=np.sqrt(np.diag(vc[i]))
            near=np.where((t>=days.min()-.5)&(t<=days.max()+.5),dist[i],np.inf)
            rows.append(dict(kind=kind,site=site,lon=lon[i],lat=lat[i],interval=label,
               nearest=near.min() if np.isfinite(near.min()) else np.nan,ssh=R[i]@(wt*alpha),u=u,v=v,
               sd_u=sig[0],sd_v=sig[1],cov_uv=vc[i,0,1],prior_u=prior[i,0,0]**.5,prior_v=prior[i,1,1]**.5,
               speed_times_duration_km=0. if len(days)==1 else np.hypot(u,v)*86400*len(days)*.25/1000))
    a=pd.DataFrame(rows)
    print(a.query('site=="east1" and interval in ("D00","first3","second","last","mean15")')[['kind','interval','u','v','sd_u','sd_v','prior_u']].round(3).to_string(index=False),flush=True)
    return a
if __name__=='__main__':
    diagnostics()
    r=pd.concat([uncertainty(kind) for kind in ('all','smooth','short','long','noisy','precise')],ignore_index=True)
    r.to_csv(ROOT/'current_uncertainty.csv',index=False,float_format='%.9f')
