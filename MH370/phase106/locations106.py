"""Probe actual square interiors in sources independent of the zenodo tables."""
from coverage106 import *
import dense
from pyproj import Transformer
from rasterio.windows import Window
def sites():
    df=pd.read_csv(P106/'contrast.csv')
    cases=[('mix240','240','archived'),('chart','orig','both'),('prior','orig','uniform')]
    q=[(f'SQ{u.rank:02d}',u.block_si,u.block_di) for u in targets.itertuples()]
    for lab,c,k in cases:
        t=df[(df.case==c)&(df.layer==k)].iloc[0]
        q.append((lab,t.win_i,t.win_j))
    return q
def grid(i,j,n):
    off=(np.arange(n)+.5)*10/n
    x,y=coords((se[5*i]+off)[:,None],de[5*j]+off)
    return x.ravel(),y.ravel()
crs=Transformer.from_crs(4326,3857,always_xy=True)
def read(f,px,py):
    t=f.transform
    i=np.floor((px-t.c)/t.a).astype(int);j=np.floor((py-t.f)/t.e).astype(int)
    ok=(i>=0)&(i<f.width)&(j>=0)&(j<f.height)
    v=np.full(len(i),np.nan)
    if ok.any():
        a,b=i[ok],j[ok]
        tile=f.read(1,window=Window(a.min(),b.min(),np.ptp(a)+1,np.ptp(b)+1))
        v[ok]=tile[b-b.min(),a-a.min()]
    return v
def investigate(n):
    out=[]
    with dense.ExitStack() as stack:
        img={k:stack.enter_context(dense.rio.open(dense.tif(k))) for k in dense.fixedkeys}
        dem=stack.enter_context(dense.rio.open(next((R103/'phase2').glob("Southern*.tif"))))
        for lab,i,j in sites():
            x,y=grid(i,j,n)
            data=np.array([read(f,x,y) for f in img.values()])
            valid=(data>0)&(data<256)
            cov=np.any(valid,axis=0)
            bath=read(dem,*crs.transform(x,y));deep=bath[(bath> -10000)&(bath<0)]
            cap,chart,trace,boat=crosses(x,y)
            inside,green=old.chart(x,y)
            use=np.s_[5*i:5*i+5,5*j:5*j+5]
            px,py=coords(se[5*i]+5,de[5*j]+5)
            back_s,back_d=toSD(x,y)
            inside_sq=(abs(back_s-se[5*i]-5)<5)&(abs(back_d-de[5*j]-5)<5)
            out.append(dict(id=lab,n=n,x=px,y=py,roundtrip=inside_sq.mean(),
                gmrt=raw['has_bathy'][use].mean(),orig_ga=raw['mosaic_frac'][use].mean(),
                ga150=len(deep)/len(x),mean_m=deep.mean() if len(deep) else np.nan,
                ga5=cov.mean(),**{k:v.mean() for k,v in zip(img,valid)},cap=cap.mean(),chart=chart.mean(),
                inside=inside.mean(),trace=trace.mean(),armada=(boat<=5.5).mean(),arm8=(boat<=8).mean(),
                open_chart=np.mean(~cov&~chart&(boat>5.5)),open_trace=np.mean(~cov&~trace&(boat>5.5))))
    return pd.DataFrame(out)
if __name__=='__main__':
    z=pd.concat([investigate(n) for n in (128,384)],ignore_index=True)
    z.to_csv(P106/'sites.csv',index=False,float_format='%.12g')
    print(z[z.n==384].round(4).to_string(index=False))
