"""Read nearest hourly reanalysis grid and retain neighbourhood, without mixing changing swell partitions."""
from sea import *
import pandas as pd,numpy as np,netCDF4 as nc
def run():
    centers=pd.read_csv(HOME.parent/'phase37'/'environment.csv')
    obs=pd.read_csv(HOME.parent/'phase37'/'plates.csv')
    out=[];summary=[]
    with nc.Dataset(CACHE/'hour.body') as a,nc.Dataset(CACHE/'partitions.body') as b:
        for k in ('time','latitude','longitude'):assert np.array_equal(a[k][:],b[k][:])
        t=a['time']
        t0=nc.date2num(pd.Timestamp('2014-03-23').to_pydatetime(),t.units)
        assert np.allclose((t[:]-t0)*24,np.arange(24))
        lat=a['latitude'][:].astype('f8');lon=a['longitude'][:].astype('f8')
        for c in centers.itertuples():
            i=int(np.argmin(abs(lat-c.y)));j=int(np.argmin(abs(lon-c.x)))
            for m in range(3,6):
                for iv in range(i-1,i+2):
                    for jv in range(j-1,j+2):
                        dat=dict(scene=c.scene,central=iv==i and jv==j and m==4,hour=m,x=lon[jv],y=lat[iv])
                        for z in [a,b]:
                            for k,v in z.variables.items():
                                if v.ndim!=3:continue
                                item=v[m,iv,jv]
                                dat[k]=np.nan if np.ma.is_masked(item) else float(item)
                        dat['wind_to']=np.degrees(np.arctan2(dat['uwnd'],dat['vwnd']))%360
                        dat['stokes_to']=np.degrees(np.arctan2(dat['uuss'],dat['vuss']))%360
                        dat['hs_check']=np.sqrt(np.nansum([dat['phs%d'%k]**2 for k in range(4)]))
                        out.append(dat)
            for v in obs[obs.scene==c.scene].itertuples():
                ix=int(np.argmin(abs(lat-v.y)));jx=int(np.argmin(abs(lon-v.x)))
                for k in range(4):
                    def val(name):
                        item=b[name+str(k)][4,ix,jx]
                        return np.nan if np.ma.is_masked(item) else float(item)
                    direction=(val('pdir')+180)%360
                    lam=val('plp');period=val('ptp')
                    speed=lam/period if period>0 else np.nan
                    summary.append(dict(figure=v.figure,scene=v.scene,obj=v.object,cell_x=lon[jx],cell_y=lat[ix],
                          partition=k,hs=val('phs'),period=period,wavelength=lam,windfrac=val('pws'),to=direction,
                          spread=val('pspr'),speed=speed,shift_015=speed*.15,shift_016=speed*.16))
    z=pd.DataFrame(out);p=pd.DataFrame(summary)
    z.to_csv(HOME/'hourly.csv',index=False,float_format='%.7f')
    p.to_csv(HOME/'spectrum.csv',index=False,float_format='%.7f')
    print(z[z.central][['scene','x','y','hs','hs_check','wind_to','stokes_to','dir','dp','pdir0','ptp0','plp0']].round(2).to_string(index=False))
    print(p[p.scene==4].drop_duplicates(subset=['cell_x','cell_y','partition']).round(2).to_string(index=False))
if __name__=='__main__':run()
