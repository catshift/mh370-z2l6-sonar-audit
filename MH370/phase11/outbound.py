"""Civil flight track checks. Data/credit: ATC-Caption-2025 v2, see SOURCES.md."""
from inputs import *
from pyproj import Transformer
XYZ=Transformer.from_crs(4979,4978,always_xy=True)
# Report PDF p.5. Elevations are used as supplied. Heights above the reference ellipsoid
# can differ from field elevation. A free vertical mismatch is not fitted to MH370.
STATIONS={'BW':(100.394659,5.472131,56.),'KB':(102.293778,6.163639,70.),
    'Langkawi':(99.745843,6.337545,439.),'Senai':(103.663571,1.638919,168.),
    'Subang':(101.53486,3.135911,309.),'Kuantan':(103.212203,3.775827,79.),
    'Genting':(101.783303,3.441029,5804.)}
MATRIX=[(a+'_SSR_MH370',b+'_ADSB_MH370') for a in STATIONS for b in ['KT','Genting']]
MATRIX += [('Langkawi_SSR_'+a,'Genting_ADSB_'+a) for a in ['UAE343','SIA68','IGO053']]
MATRIX += [('KB_SSR_'+a,'KT_ADSB_'+a.split('_')[0]) for a in ['CES5093_A','CES5093_B','BBC086']]
def robust(x):
    y=np.asarray(x)
    return 1.4826*np.median(abs(y-np.median(y)))
def angles(v):
    return (v+180.)%360.-180.
def slant(station,x,y,z):
    a,b,h=STATIONS[station]
    start=np.array(XYZ.transform(a,b,h*.3048))
    end=np.column_stack(XYZ.transform(x,y,z*.3048))
    return np.linalg.norm(end-start,axis=1)/1852.
def forward(station,t,d):
    a,b,h=STATIONS[station]
    return G.fwd(np.full(len(t),a),np.full(len(t),b),t,d*1852.)[:2]
def ground(station,t,r,z):
    """Solve WGS84 line-of-sight distance for given azimuth and geometric height."""
    t,r,z=[np.asarray(q,float) for q in np.broadcast_arrays(t,r,z)]
    assert t.ndim==1 and (r>0.).all()
    h=STATIONS[station][2]
    dh=(z-h)*.3048/1852.
    keep=r>np.abs(dh)
    # Near overhead, horizontal distance is not defined if vertical separation exceeds measured slant.
    d=np.sqrt(np.maximum(0.,r*r-dh*dh))
    for j in range(4):
        x,y=forward(station,t,d)
        c=slant(station,x,y,z)
        d+=np.where(keep,(r-c)*r/np.maximum(d,.001),0.)
    x,y=forward(station,t,d)
    assert np.max(abs(slant(station,x,y,z)-r)[keep],initial=0.)<.00001
    return np.where(keep,x,np.nan),np.where(keep,y,np.nan)
def reference(station,x,y):
    a,b,_=STATIONS[station]
    t,_,d=G.inv(np.full(len(x),a),np.full(len(x),b),x,y)
    return t%360,d/1852.
def reports(name):
    a=read(name)
    t=a.loc[(a.type>0)&a.lon.notna()&a.lat.notna()&a.rho.notna()&a.theta.notna()].drop_duplicates().copy()
    assert not t.ToD.duplicated().any(),name
    if name=='BW_SSR_MH370' or name=='BW_PSR_MH370':
        c=read(name+'_corrected').loc[t.index]
        assert (c.ToD==t.ToD).all()
        t['thetaC']=c.theta;t['lonC']=c.lon;t['latC']=c.lat
    return t.sort_values('ToD').reset_index(drop=True)
def broadcast(name,t):
    a=read(name).dropna(subset=['lon','lat','galt'])
    q=a.groupby('ToD')[['lon','lat','galt']].median().reset_index()
    u=q.ToD.to_numpy()
    i=np.searchsorted(u,t)
    j=np.clip(i,1,len(u)-1)
    gap=np.where((t>=u[0])&(t<=u[-1]),u[j]-u[j-1],np.inf)
    gap=np.where((u[j]==t)|(u[j-1]==t),0.,gap)
    return gap,*[np.interp(t,u,q[k]) for k in ('lon','lat','galt')]
def pair(ra,ad,shift=0.,station=None):
    if station is None:station=ra.split('_')[0]
    t=reports(ra)
    gap,x,y,z=broadcast(ad,t.ToD.values+shift)
    ok=gap<=10.
    if not ok.any():return pd.DataFrame()
    q=t.loc[ok].reset_index(drop=True)
    x=x[ok];y=y[ok];z=z[ok]
    tr,d=reference(station,x,y)
    ref=slant(station,x,y,z)
    rho=q.rho.values;theta=q.theta.values
    w=pd.DataFrame(dict(rad=ra,ads=ad,t=q.ToD,shift=shift,gap=gap[ok],ft=z,fl=q.FL,
                        rho=rho,slant_nm=rho-ref,theta=theta,az_err=angles(theta-tr),horizontal_nm=rho-d))
    def add(key,X,Y):
        b,_,r=G.inv(x,y,np.asarray(X),np.asarray(Y))
        w[key]=r
        w[key+'_radial']=r*np.cos(np.deg2rad(b-tr))
        w[key+'_tangent']=r*np.sin(np.deg2rad(b-tr))
    add('csv',q.lon,q.lat)
    add('xy',q.lon2,q.lat2)
    add('raw',*ground(station,theta,rho,z))
    if 'thetaC' in q:
        w['az_corr']=angles(q.thetaC-tr)
        w['adjust']=angles(q.thetaC-q.theta)
        ta,da=reference(station,q.lon.values,q.lat.values)
        add('csvMinus06',*forward(station,ta-.6,da))
        early=w.t<(w.t.min()+w.t.max())/2.
        # One constant correction trained on the opposite half, then translated in the same geometry.
        def outside(z):return np.where(early,np.median(z[~early]),np.median(z[early]))
        add('csvSplit',*forward(station,ta-outside(angles(ta-tr)),da))
        add('rawSplit',*ground(station,theta-outside(angles(theta-tr)),rho,z))
        add('splitBoth',*ground(station,theta-outside(angles(theta-tr)),rho-outside(rho-ref),z))
        add('csvC',q.lonC,q.latC)
        add('corr',*ground(station,q.thetaC.values,rho,z))
        add('minus06',*ground(station,theta-.6,rho,z))
    return w
def summarize(q):
    out=[]
    for (ra,ad,t),f in q.groupby(['rad','ads','shift']):
        for gap in ([2.,5.,10.] if t==0. else [5.]):
            a=f[f.gap<=gap]
            if not len(a):continue
            kw=dict(radar=ra,ads=ad,shift=t,gap=gap,n=len(a),
                range_bias=a.slant_nm.median(),range_mad=robust(a.slant_nm),az_bias=a.az_err.median(),az_mad=robust(a.az_err))
            for col in ['csv','xy','raw','csvC','corr','minus06','csvMinus06','csvSplit','rawSplit','splitBoth']:
                if col not in a:continue
                d=a[col].dropna()
                if not len(d):continue
                out.append(dict(**kw,choice=col,count=len(d),median=d.median(),mean=d.mean(),rmse=np.mean(d*d)**.5,
                   p90=d.quantile(.9),high=d.max(),radial=a[col+'_radial'].median(),tangent=a[col+'_tangent'].median()))
    return pd.DataFrame(out)
def main():
    pairs=[]
    for rad,ads in MATRIX:
        for shift in ([-2.,-1.,-.5,0.,.5,1.,2.] if rad.startswith('BW') else [0.]):
            q=pair(rad,ads,shift)
            if len(q):pairs.append(q)
    allp=pd.concat(pairs,ignore_index=True)
    a=summarize(allp)
    save(a,'adsb_check')
    b=allp.query("rad=='BW_SSR_MH370' and shift==0").copy()
    # Retain time and derived errors only.
    save(b.drop(columns=['rho','theta','ft','fl','shift']),'outbound_errors')
    print(a.query("gap==5 and shift==0 and radar=='BW_SSR_MH370'")[['ads','choice','n','median','p90','radial','tangent']].round(2).to_string(index=False))
    print(a.query("gap==5 and shift==0 and choice=='raw'")[['radar','ads','count','range_bias','az_bias','median']].round(4).to_string(index=False))
if __name__=='__main__':main()
