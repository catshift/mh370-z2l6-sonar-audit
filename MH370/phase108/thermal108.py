"""Same-orbit M15 radiance. Retain map weighting but count geographic centres only once."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase18'))
import scene as s

def save(df,fn):
    opts={'compression':dict(method='gzip',mtime=0)} if fn.endswith('.gz') else {}
    df.to_csv(P/fn,index=False,float_format='%.11g',**opts)

def measure(d,lon,lat):
    t=d['trans']
    i=int(np.floor((lat-t.f)/t.e));j=int(np.floor((lon-t.c)/t.a))
    a,b=np.mgrid[i-15:i+16,j-15:j+16]
    dx=s.geod(lon,lat,d['x'][b],d['y'][a])
    ir=d['ir'][a,b].astype(float)
    assert np.isfinite(ir).all() and ir.min()>0 and np.min(dx)==dx[15,15]
    reg=dx<=1.; ann=(dx>=2.)&(dx<=4.)
    sky=np.mean(d['good'][a[ann],b[ann]])
    bg=np.median(ir[ann]);bg2=np.median(ir[(dx>=3)&(dx<=6)])
    # Also suppress repeated radiance codes entirely as a stress test.
    # Distinct raw detector samples can share a code.
    bg3=np.median(np.unique(ir[ann]))
    mid=ir[15,15];r=ir[reg]
    return dict(lon=lon,lat=lat,row=i+d['off'][0],col=j+d['off'][1],sky=sky,
        good=d['good'][i,j],sample=d['sample'][i,j],centre=mid,n_grid=reg.sum(),n_code=len(np.unique(r)),
        hot=r.max(),cold=r.min(),bg=bg,bg2=bg2,bg3=bg3,delta=mid-bg,upper=r.max()-bg,
        lower=r.min()-bg,wide=mid-bg2,distinct=mid-bg3)

def main():
    a=pd.read_csv(P.parent/'phase87/field.csv')
    t=a[a.target].iloc[0]
    d=s.read(box=(92,2.65,95.6,6.65),layers=('rad','flag','sample','ir'))
    pts=pd.DataFrame([dict(id=k,target=r.target,**measure(d,r.lon,r.lat)) for k,r in a.iterrows()])
    save(pts,'lights.csv')
    print(pts[pts.target].T)
    assert abs(pts.loc[pts.target,'centre'].item()-t.ir)<1.e-7
    controls=[]
    # Same fractional phase on WB's grid. Limit the entire outer annulus
    # to <=86 km from a point estimated to be >100 km offshore.
    for y in range(-176,177,8):
        for x in range(-176,177,8):
            lon=t.lon+d['trans'].a*x;lat=t.lat+d['trans'].e*y
            az,_,m=s.G.inv(t.lon,t.lat,lon,lat)
            if not 10000<=m<=80000:continue
            if min(s.geod(lon,lat,a.lon.values,a.lat.values))<6.:continue
            v=measure(d,lon,lat)
            controls.append(dict(km=m/1000,sector=int((az%360)//30),**v))
    c=pd.DataFrame(controls)
    assert not c.duplicated(['row','col']).any()
    c['keep']=c.good&(c.sky>=.90)
    print('all',len(c),'clear',c.keep.sum())
    save(c,'control.csv.gz')

if __name__=='__main__':main()
