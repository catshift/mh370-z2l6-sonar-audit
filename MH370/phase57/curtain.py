"""Read oriented nearest-neighbour strips from the public deep-tow mosaic."""
from pathlib import Path
import sys
P57=Path(__file__).resolve().parent
sys.path.insert(0,str(P57.parent/'phase55'))
from dense import *
import matplotlib.pyplot as plt
C57=P57/'.cache';C57.mkdir(exist_ok=True)
def targets57():
    a=pd.read_csv(P57.parent/'phase54'/'contacts.csv')
    d=a[(a.sensor=='Tow')&(a.unit=='ground')&(a.model=='ga')&a.h.between(0,250)&a.record.between(0,1050)]
    q=d[['ref','x','y','course','record','h']].copy().reset_index(drop=True)
    q.course%=180
    c=pd.read_csv(P55/'components.csv')
    b=c[c.tag=='Q01'].iloc[:2]
    for j,r in enumerate(b.itertuples()):q.loc[len(q)]=[f'Q1{j}',r.inner_x,r.inner_y,53.,np.nan,np.nan]
    return q
def read_scene(f,x,y,radius=5400):
    e,n=data.scales(y)
    t=f.transform
    x0=(x-t.c)/t.a-.5;y0=(y-t.f)/t.e-.5
    dx=1/(e*t.a);dy=1/(n*t.e)
    i=np.arange(int(x0-radius*dx)-2,int(x0+radius*dx)+4)
    j=np.arange(int(y0+radius*dy)-2,int(y0-radius*dy)+4)
    z=data.readij(f,i,j)
    return z,x0-i[0],y0-j[0],dx,dy
def rotate(scene,course,step=5,A=4000,B=3500):
    z,i,j,dx,dy=scene
    s=np.sin(np.deg2rad(course));c=np.cos(np.deg2rad(course))
    x=np.arange(-B,B+.1,step,dtype='f')[None,:];y=np.arange(A,-A-.1,-step,dtype='f')[:,None]
    a=(i+dx*(s*y+c*x)).astype('f');b=(j+dy*(c*y-s*x)).astype('f')
    q=cv2.remap(z,a,b,cv2.INTER_NEAREST,borderMode=cv2.BORDER_CONSTANT,borderValue=0)
    im=255-q.astype('f')
    im[q==0]=np.nan
    return im
def inspect():
    q=targets57()
    print(q[['ref','course','record']].round(1).to_string())
    fig,axs=plt.subplots(3,4,figsize=(15,12))
    with rio.open(data.tif('Tow')) as f:
        for ix,ax in zip([0,2,4,6,7,10,12,15,19,23,27,len(q)-2],axs.ravel()):
            r=q.iloc[ix]
            w=rotate(read_scene(f,r.x,r.y),r.course)
            ax.imshow(w,extent=(-3500,3500,-4000,4000),cmap='gray',vmin=0,vmax=150)
            for z in [r.record,-r.record]:ax.plot([z,z],[-1600,1600],c='cyan',lw=1)
            ax.scatter([0],[0],marker='+',color='orange')
            ax.set_yticks([]);ax.set_title(f'{ix} {r.ref[:12]}  {r.course:.1f}')
    fig.tight_layout();fig.savefig(P57/'preview_strips.png',dpi=77)
if __name__=='__main__':inspect()
