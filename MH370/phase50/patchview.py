"""Local 5 m paired mosaic vs broad-scale bathymetry and multibeam intensity."""
from rank import *
from terrain import region as window_read
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import cv2
def fresh(x0,y0,R=3000):
    e,n=data.scales(y0)
    xx=x0+np.arange(-R+2.5,R,5)/e
    yy=y0-np.arange(-R+2.5,R,5)/n
    with ExitStack() as stack:
        out={}
        for k in ('Tow','AUV','DHJ'):
            f=stack.enter_context(rio.open(data.tif(k)))
            v=read_strip(f,xx,yy)
            echo,valid=data.strength(v,k)
            out[k]=np.where(valid,echo,np.nan)
        for k,p in [('depth',DEPTH),('mb',data.CACHE/'phase1'/'mbes.tif')]:
            f=stack.enter_context(rio.open(p))
            z,i,j=window_read(f,xx,yy,4)
            out[k]=aggregate(z,j,i,order=1)
    return out
def preview():
    pts=pd.read_csv(OUT/'ranking.csv')
    q=pts[pts.metric=='dark'].iloc[:4]
    fig,axs=plt.subplots(4,4,figsize=(14,14))
    for a,r in zip(axs,q.itertuples()):
        q=fresh(r.x,r.y,3000)
        for j,(k,low,high) in enumerate([('Tow',0,135),('AUV',0,135),('depth',-4400,-3450),('mb',-49,-28)]):
            axis=a[j]
            axis.imshow(q[k],vmin=low,vmax=high,cmap='gray' if j<2 else 'viridis',extent=[-3,3,-3,3],interpolation='antialiased')
            axis.add_patch(plt.Circle((0,0),1,color='coral',fill=False,lw=1))
            axis.set_title(f'{r.rank} {k}  {r.x:.3f} {r.y:.3f}')
            axis.set_xticks([]);axis.set_yticks([]);axis.set_facecolor('#23323C')
    plt.tight_layout();fig.savefig(OUT/'preview_check.png',dpi=82);plt.close(fig)
if __name__=='__main__':preview()
