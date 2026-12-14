"""Register full 2022 M04 label against the 5 m native display; compare a small local rotation-free displacement null."""
from pathlib import Path
import sys
P81=Path(__file__).resolve().parent;C81=P81/'.cache';C81.mkdir(exist_ok=True)
sys.path[:0]=[str(P81.parent/p) for p in ('phase79','phase80')]
from strip79 import *
import components80 as core
from review import fit
from scipy.ndimage import binary_erosion,binary_dilation,label
def samples(sensor='Go'):
    q=core.read(sensor)
    alt=np.load(core.C80/('alt_'+sensor+'.npz'))['alt']
    tr,x,y,a=core.geometry(sensor,q)
    return pd.DataFrame(dict(x=x,y=y,a=a,i=q[:,1],j=q[:,0],value=q[:,2],foot=q[:,3],alt=alt))
def m04(limit=26,margin=0):
    im=np.array(Image.open(ROOT/'phase6'/'.cache'/'map3.jpeg')).astype(float)
    dist=np.linalg.norm(im-[186,213,255],axis=-1)
    q,n=label(dist<limit,np.ones((3,3)))
    m=(q==q[891,429])
    assert q[891,429]!=0
    assert 80<=m.sum()<=600
    if margin:m=(binary_erosion if margin<0 else binary_dilation)(m,structure=np.ones((3,3)),iterations=abs(margin))
    assert m.any()
    return m
def template():
    g=fit(3)
    _,xy,uv3=g
    x0,y0=xy(429.,891.)
    with rio.open(ga.tif('Go')) as f:
        i,j=(~f.transform)*(x0,y0)
        ix=np.arange(int(i)-650,int(i)+650);iy=np.arange(int(j)-650,int(j)+650)
        x=f.transform.c+(ix+.5)*f.transform.a
        y=f.transform.f+(iy+.5)*f.transform.e
        a=ga.readij(f,ix,iy)
        alt=np.zeros_like(a,'u1')
        with ga.ExitStack() as stack:
            for key,s in ga.mask_sources(stack).items():
                if key!='Go':alt|=ga.readxy(s,x,y)
    yy,xx=np.meshgrid(y,x,indexing='ij')
    u,v=uv3(xx,yy)
    five,nine,large=core.calc(a)
    tab=[];regions=[]
    for limit in [14,20,26,32]:
        for margin in [-1,0,1]:
            m=m04(limit,margin)
            mask=sample(m.astype(float),u,v,0)==1
            sy,sx=np.where(m)
            s,c=sc(*xy(sx,sy))
            col=dict(limit=limit,margin=margin,chart_pixels=m.sum(),area_nom=m.sum()*g[0]['mx']*g[0]['my']*1.e-6,
                s_min=s.min(),s_max=s.max(),c_min=c.min(),c_max=c.max(),n=mask.sum())
            fields=dict(valid=ga.usable(a),other=alt>0,flat5=five,flat9=nine,flat21=large,v243=a==243,
                c243=(a==243)&(nine>0),c253=(a==253)&(nine>0),low=a<10)
            for name,b in fields.items():col[name]=np.mean(b[mask])
            tab.append(col)
            if limit==26 and margin==0:
                np.savez_compressed(C81/'m04.npz',a=a,x=x,y=y,mask=mask,c9=nine,c21=large)
                for name,b in fields.items():
                    regions.append(dict(field=name,centre=b[mask].mean()))
    table=pd.DataFrame(tab)
    table.to_csv(P81/'m04.csv',index=False,float_format='%.8f')
    print(table[['limit','margin','chart_pixels','area_nom','valid','other','c243','flat9','flat21']].round(4).to_string(index=False))
    ref=m04()
    ry,rx=np.where(ref);cy,cx=np.mean(ry),np.mean(rx)
    # Use subpixels of the symbol, arranged in 10x10 slots, to compare whole-shape frequencies.
    du,dv=np.meshgrid(np.arange(10)/10-.45,np.arange(10)/10-.45)
    a=(rx[:,None]+du.ravel()[None]).ravel();b=(ry[:,None]+dv.ravel()[None]).ravel()
    u=uv3(*xy(a,b));assert np.max(abs(u[0]-a))<1.e-4
    # one sample per map pixel is too coarse. Rasterize ALL core centers into 2022-pixel cells.
    d=samples();d=d[(d.foot>=9)&(d.alt==0)]
    uu,vv=uv3(d.x.values,d.y.values)
    ci,cj=np.floor(uu+.5).astype(int),np.floor(vv+.5).astype(int)
    kernels=[]
    dx,dy=offsets(30,120)
    dx=np.r_[0,dx];dy=np.r_[0,dy]
    for val in ['243','253','all']:
        # Project without clipping, including positions below the 2022 chart.
        weights=np.zeros((1400,1700))
        use=(ci>=-180)&(ci<1520)&(cj>=-180)&(cj<1220)
        if val!='all':use&=d.value==int(val)
        np.add.at(weights,(cj[use]+180,ci[use]+180),d.a[use])
        lifts=[]
        for start in range(0,len(dx),512):
            j=slice(start,start+512)
            w=weights[ry+180+dy[j,None],rx+180+dx[j,None]].sum(axis=1)
            lifts.extend(w)
        l=np.asarray(lifts)
        kernels.append(dict(val=val,n=len(l)-1,actual=l[0],mean=l[1:].mean(),hi=l[1:].max(),n_at_least=(l[1:]>=l[0]-1.e-10).sum()))
    pd.DataFrame(kernels).to_csv(P81/'m04_control.csv',index=False,float_format='%.10f')
    print(kernels)
if __name__=='__main__':template()
