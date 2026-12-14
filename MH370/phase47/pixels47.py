"""Evaluate OLS display values around all 15 NPP sources. No contemporaneous DMSP ephemeris assumed."""
from swath import *
from pyproj import Geod
G=Geod(ellps='WGS84')
def points(name):
    v=pd.read_csv(HERE.parent/'phase18'/'positives.csv').query('inner==3').reset_index(drop=True)
    for i in (2,6):
        if name.startswith('pos'+str(i)):
            r=v.iloc[0 if i==2 else 1]
            yield -i,r.x,r.y
    if name.startswith('light'):
        t=pd.read_csv(HERE.parent/'phase19'/'alternatives.csv')
        for r in t[t.delta==0].itertuples():yield r.component,r.x,r.y
def run():
    rows=[]
    for r in pd.read_csv(HERE/'screen.csv').itertuples():
        if not r.nvalid or r.site=='arc':continue
        z,x,y=read(r.id)
        a=[read(r.id,k)[0] for k in ['flag','samples','tir']]
        for item,u,v in points(r.id):
            j,i=np.argmin(abs(y-v)),np.argmin(abs(x-u))
            if z[j,i]>63:continue
            xx,yy=np.meshgrid(x,y)
            d=G.inv(np.full_like(xx,u),np.full_like(xx,v),xx,yy)[2]/1e3
            b=z[(z<=63)&(d>=20)&(d<=50)]
            for k in (1,3,5,10,22,50):
                m=(z<=63)&(d<=k)
                if not m.any():continue
                good=z[m]
                rows.append(dict(id=r.id,item=item,x=u,y=v,r=k,count=m.sum(),nearest=d[j,i],dn=z[j,i],flag=a[0][j,i],
                   sample=a[1][j,i],tir=a[2][j,i],high=good.max(),mean=good.mean(),bg=np.median(b),p95=np.percentile(b,95),
                   fraction=(b>=good.max()).mean()))
    d=pd.DataFrame(rows)
    d.to_csv(HERE/'pixels.csv',index=False,float_format='%.7f')
    print(d[d.r==5][['id','item','dn','flag','high','mean','bg','p95','fraction']].round(3).to_string(index=False))
if __name__=='__main__':run()
