"""Read data points, not illustrative features, from Figure S4 in the 2023 supplement."""
import numpy as np,pandas as pd,zipfile,io
from PIL import Image
from herbert import CACHE,HOME
def extract():
    with zipfile.ZipFile(CACHE/'Lepas supplemental Commons.docx') as z:
        a=np.asarray(Image.open(io.BytesIO(z.read('word/media/image5.png'))).convert('RGB'))
    assert a.shape==(2070,3993,3)
    colors=a[[385,457,527,602,670],350,:]
    ids=[2410,2632,3003,3306,7228]
    for idx,col in zip(ids,colors):
        series=[]
        for day in range(155):
            x=int(round(3752.35-22.809*day))
            # Ignore legend. Require exact RGB, omit samples hidden behind other curves.
            u=800 if x<800 else 310
            yy=np.nonzero((a[u:1800,x,:]==col).all(axis=1))[0]+u
            series.append((26-(np.median(yy)-639.5)/170.) if len(yy) else np.nan)
        yield idx,np.asarray(series)
def estimate():
    x,y,t=np.load(CACHE/'Feb25.npy',mmap_mode='r')
    rows=[]
    for idx,v in extract():
        print(idx,'visible',np.isfinite(v).sum(),v[::15].round(2))
        for key,q in [('00',t[:,::2]),('12_before',np.c_[t[:,0],t[:,1::2]]),
                      ('12_after',np.c_[t[:,1::2],t[:,-1]]),
                      ('avg_after',np.c_[(t[:,::2][:,:-1]+t[:,1::2])/2,t[:,-1]])]:
            ok=np.isfinite(v)
            err=np.sqrt(np.mean((q[:,ok]-v[ok])**2,axis=1))
            order=np.argsort(err)
            i=order[0]
            rows.append(dict(figure_id=idx,source=key,count=ok.sum(),same_id_err=err[idx-1],best_id=i+1,
                             first_err=err[i],second_err=err[order[1]],x0=x[i,0],y0=y[i,0],xe=x[i,-1],ye=y[i,-1]))
    r=pd.DataFrame(rows)
    r.to_csv(HOME/'figure_matches.csv',index=False,float_format='%.6f')
    print(r.round(4).to_string(index=False))
if __name__=='__main__':estimate()
