"""Estimate how often paired sonar maxima come from rough seabed.
Compare against random equal area cells and the same local swaths.
"""
from footprint import load,flag,cell_area,scales,HOME,CACHE
from geodata import square,bathy_path,rio
import numpy as np,pandas as pd
import warnings,sys
def draw(centres,n=6000,m=12,seed=18206):
    x,y,z=load()
    f=flag('AUV')|flag('Tow')
    mask=(z&f)==f
    masses=cell_area(y)
    j,i=np.nonzero(mask)
    size=masses[j]
    rng=np.random.default_rng(seed)
    pos=rng.choice(len(j),size=n,replace=False,p=size/size.sum())
    out=[dict(kind='area',number=a+1,x=x[i[t]],y=y[j[t]]) for a,t in enumerate(pos)]
    for c in centres.itertuples():
        mx,my=scales(c.y)
        l,r=np.searchsorted(x,[c.x-5100/mx,c.x+5100/mx])
        u,b=np.searchsorted(-y,[-c.y-5100/my,-c.y+5100/my])
        jj,ii=np.nonzero(mask[u:b,l:r]);jj+=u;ii+=l
        d=np.hypot((x[ii]-c.x)*mx,(y[jj]-c.y)*my)
        ok=(d>=2000)&(d<=5000)
        ii,jj=ii[ok],jj[ok]
        if len(jj)==0:continue
        pos=rng.choice(len(jj),size=min(m,len(jj)),replace=False,p=masses[jj]/masses[jj].sum())
        out.extend(dict(kind='local',number=c.number,x=x[ii[t]],y=y[jj[t]]) for t in pos)
    return pd.DataFrame(out)
def estimate(s):
    results=[]
    with rio.Env(GDAL_CACHEMAX=600000000),rio.open(bathy_path()) as r,warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        for p in s.sort_values(['y','x']).itertuples():
            z,e,n,st=square(r,p.x,p.y,1000)
            d=np.hypot(e[None,:],n[:,None])
            dz=np.gradient(z)
            valid=d<=1000
            v=np.rad2deg(np.arctan(np.hypot(*dz)/st))[valid]
            z0=-z[valid]
            results.append(dict(idx=p.Index,depth_m=-z[np.unravel_index(d.argmin(),d.shape)],relief_m=np.nanmax(z0)-np.nanmin(z0),
                            slope_p90=np.nanpercentile(v,90),steep_frac=(v>15).mean(),depth_share=np.isfinite(z0).mean(),slope_share=np.isfinite(v).mean()))
    return s.join(pd.DataFrame(results).set_index('idx'))
def compare(path='peaks',n=100):
    raw=pd.read_csv(HOME/(path+'.csv.gz'),low_memory=False)
    t=raw.query("key=='AUV+Tow'")[['number','x','y']].copy()
    t['kind']='peak'
    controls=draw(t.head(n))
    df=estimate(pd.concat([t,controls],ignore_index=True))
    df.to_csv(HOME/(path+'_terrain.csv.gz'),index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    report(df,path,n)
def report(df,path,n=100):
    df=df.copy()
    df['rough']=df.slope_p90>15.
    rows=[]
    for ok in [0,.9]:
        a=df[df.slope_share>=ok]
        top=a[(a.kind=='peak')&(a.number<=n)]
        b=a[a.kind=='local'].groupby('number').mean(numeric_only=True).reindex(top.number).dropna().reset_index()
        for k,r in [('top',top),('rest',a[(a.kind=='peak')&(a.number>n)]),('area',a[a.kind=='area']),('local',b)]:
            rows.append(dict(min_share=ok,kind=k,n=len(r),rough_share=r.rough.mean(),p90_median=r.slope_p90.median(),
                        relief_median=r.relief_m.median(),steep_mean=r.steep_frac.mean(),depth_median=r.depth_m.median()))
        cmp=top.set_index('number').join(b.set_index('number'),rsuffix='_bg',how='inner')
        print('paired sites, fraction higher p90 slope, paired average difference degrees:',len(cmp),
              (cmp.slope_p90>cmp.slope_p90_bg).mean(),(cmp.slope_p90-cmp.slope_p90_bg).mean())
    out=pd.DataFrame(rows)
    print(out.round(3).to_string(index=False))
    out.to_csv(HOME/(path+'_relief.csv'),index=False,float_format='%.7f')
if __name__=='__main__':compare(*sys.argv[1:])
