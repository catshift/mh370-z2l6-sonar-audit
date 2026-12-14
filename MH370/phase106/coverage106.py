"""Rebuild the 2 NM chart without using the archived coverage values. Keep missingness explicit."""
from pathlib import Path
import sys
P106=Path(__file__).resolve().parent;C106=P106/'.cache';C106.mkdir(exist_ok=True)
sys.path.insert(0,str(P106.parent/'phase104'))
from summary104 import *
import targets as old
from mesh import C73,C72,NAMES,mesh,edges,aggregate
from source72 import grid72
def crosses(px,py):
    ship,_,closed=old.setup()
    boat=sep(ship.query(xyz(px,py),distance_upper_bound=9.,workers=4)[0].clip(max=9.))
    cap=old.sh.contains_xy(closed,px,py)
    inside,green=old.chart(px,py)
    return cap,np.where(inside,green,cap),old.sh.contains_xy(old.tracemap(),px,py),boat
def layers(px,py,coarse=0.,fine=0.,slope=-300.):
    cap,chart,trace,ship=crosses(px,py)
    boat=ship<=5.5
    def f(c,o,b=boat):
        return 1.-old.residual(slope,c,o,b)
    return dict(mosaic_frac=coarse,native=fine,oi18_frac=cap,chart_frac=chart,traced_frac=trace,oi2526_frac=boat,
        pod_total_ind=f(coarse,cap),pod_total_r3=f(coarse,cap,ship<=3),pod_total_r8=f(coarse,cap,ship<=8),
        fine=f(fine,cap),paper=f(coarse,chart),both=f(fine,chart),traced=f(fine,trace),
        nofix=f(fine,chart,False),nocover=f(fine,False,False))
def make():
    acc={};cnt=np.zeros(shape);maxs=np.zeros(shape);bands=[]
    for n in NAMES:
        x,y,z=grid72(n)
        with np.load(C72/(n+'_check.npz')) as f:
            assert np.allclose(x,f['x']) and np.allclose(y,f['y'])
            coarse=f['cov']
        with np.load(C73/(n+'.npz')) as f:
            num=f['n'];frac=(num-f['internal']-f['ocean'])/np.maximum(1,num)
        z=np.where((z> -10000)&(z<0),z,np.nan)
        gx=np.gradient(z,axis=1)/(111320.*(x[1]-x[0])*np.cos(np.deg2rad(y))[:,None])
        gy=np.gradient(z,(y[0]-y[1])*110940.,axis=0)
        h=np.nan_to_num(np.rad2deg(np.arctan(np.hypot(gx,gy)))).clip(0,75).astype('f')
        j,i=np.where(np.isfinite(z))
        s,d=toSD(x[i],y[j])
        a=np.floor((s-se[0])/2).astype(int);b=np.floor((d-de[0])/2).astype(int)
        use=(a>=0)&(b>=0)&(a<len(S))&(b<len(D));j,i=j[use],i[use];a,b=a[use],b[use]
        flat=a*len(D)+b
        def total(w=None):return np.bincount(flat,weights=w,minlength=cnt.size).reshape(shape)
        cnt+=total()
        np.maximum.at(maxs,(a,b),h[j,i])
        t=layers(x[i],y[j],coarse[j,i],frac[j,i],h[j,i].astype(float))
        t['mean_depth_m']=z[j,i]
        for k,v in t.items():acc[k]=acc.get(k,0)+total(v)
        bands.append(dict(band=n,n=len(i),with_ga=sum(num[j,i]>0),coarse=t['mosaic_frac'].sum(),native=t['native'].sum()))
        print(n,len(i),flush=True)
    spare=layers(GX.ravel(),GY.ravel())
    out={'has_bathy':cnt>0,'max_slope_deg':np.where(cnt>0,maxs,np.nan),'n':cnt}
    for k,v in acc.items():
        fb=np.broadcast_to(spare.get(k,np.nan),(cnt.size,)).reshape(shape)
        out[k]=np.where(cnt>0,v/np.maximum(1,cnt),fb)
    pd.DataFrame(bands).to_csv(P106/'bands.csv',index=False)
    np.savez_compressed(C106/'masks.npz',**out)
    return out
def check(t):
    errors=[]
    for k,v in t.items():
        if k not in raw:continue
        u=raw[k]
        e=np.abs(u.astype(float)-v)
        errors.append(dict(layer=k,n=u.size,inconsistent_na=np.sum(np.isnan(u)!=np.isnan(v)),
            n1e6=np.sum(e>1.e-6),n1e4=np.sum(e>.0001),n01=np.sum(e>.01),maximum=np.nanmax(e),mean=np.nanmean(e)))
    d=pd.DataFrame(errors)
    d.to_csv(P106/'replication.csv',index=False,float_format='%.12g')
    print(d.to_string(index=False),flush=True)
    assert np.array_equal(t['has_bathy'],raw['has_bathy'])
def study(t):
    results=[];a=modelA(2)
    pools={'orig':pool(aligned()),'240':np.load(C104/'b240.npy'),'252':np.load(C104/'b252.npy')}
    for k in ['archived','pod_total_ind','fine','paper','both','traced','nofix','nocover','pod_total_r3','pod_total_r8','uniform']:
        m=pod if k=='archived' else (np.zeros_like(pod) if k=='uniform' else t[k])
        for name,b in pools.items():
            row=summary(name,a,b,podmap=m)
            ii,jj=row['win_i'],row['win_j']
            lo=np.s_[5*ii:5*ii+5,5*jj:5*jj+5]
            u=.75*a[lo]+.25*b[lo]
            residual=1.-m[lo]
            results.append(dict(layer=k,**row,shareA=.75*(a[lo]*residual).sum()/(u*residual).sum(),
                     mean_pod=m[lo].mean(),bathy=t['has_bathy'][lo].mean()))
    df=pd.DataFrame(results)
    df.to_csv(P106/'contrast.csv',index=False,float_format='%.12g')
    print(df[['case','layer','prob_det','win_x','win_y','shareA','bathy','top10','orig10','sq01_rank','nodem']].round(4).to_string(index=False))
if __name__=='__main__':
    t=make() if 'reuse' not in sys.argv else dict(np.load(C106/'masks.npz'))
    check(t);study(t)
