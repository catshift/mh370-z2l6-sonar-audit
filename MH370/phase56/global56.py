"""Outside-region challenge. Approx. 100 m cells (0.001 degrees) with soundings in the 2014–17 display footprint."""
from pathlib import Path
import sys
P56=Path(__file__).resolve().parent
sys.path.insert(0,str(P56.parent/'phase55'))
from dense import *
import cv2
C56=P56/'.cache';C56.mkdir(exist_ok=True)
XS=85+(np.arange(11400)+.5)*.001
YS=-32.6-(np.arange(7600)+.5)*.001
KEYS=['Tow','AUV','DHJ','Go']
def source():
    with np.load(data.CACHE/'lattice.npz') as f:
        z=f['z']
        assert np.allclose(f['x'][::2]+.00025,XS) and np.allclose(f['y'][::2]-.00025,YS)
    p=z.reshape(7600,2,11400,2)
    cov=(p>0).sum((1,3),dtype=np.uint8)
    active=(p[:,0,:,0]|p[:,1,:,0]|p[:,0,:,1]|p[:,1,:,1])
    return cov,active
def coarse():
    cov,active=source()
    valid=np.zeros_like(cov,dtype=bool)
    height=np.zeros_like(cov)
    start=time.time();histo=np.zeros(256,'i8')
    # One-cell halo for thin footprints with no common-lattice sample.
    expanded=cv2.dilate((cov>0).astype('u1'),np.ones((3,3),'u1'))
    with rio.open(DEPTH) as f,rio.open(data.tif('Go')) as go:
        for i in range(0,len(YS),200):
            sy=slice(i,i+200)
            y=YS[sy]
            aa,bb=relative(XS,y)
            for j in range(0,len(XS),200):
                sx=slice(j,j+200);x=XS[sx]
                mask=expanded[sy,sx]>0
                if not mask.any():continue
                v,ix,iy=windowed(f,x,y,16)
                q=np.full(mask.shape,255,'u1')
                ok=np.ones(mask.shape,bool)
                for angle in ANGLES:
                    p,b=rays(v,ix,iy,150*aa,150*bb,angle)
                    ok&=b
                    q=np.minimum(p[1],q)
                valid[sy,sx]=ok
                height[sy,sx]=np.where(ok&mask,q,0)
                if (active[sy,sx]&8).any():
                    east=(aggregate(v,iy,ix+1)-aggregate(v,iy,ix-1))/(300*aa[:,None])
                    north=(aggregate(v,iy+1,ix)-aggregate(v,iy-1,ix))/(300*bb[:,None])
                    flat=np.hypot(east,north)<np.tan(np.deg2rad(2.))
                    img=read_strip(go,x,y)
                    histo+=np.bincount(img[flat&(img>0)&(img<256)],minlength=256)
            if not i%800:print('row',i,round(time.time()-start,1),flush=True)
    print('blocks',np.sum(height>=2),'elapsed',round(time.time()-start,1),'Go',histo.sum(),flush=True)
    assert histo.sum()>10000
    pd.DataFrame(dict(value=np.arange(256),n=histo)).to_csv(P56/'go.csv',index=False)
    np.savez_compressed(C56/'upper.npz',height=height,valid=valid,active=active,cov=cov)
def go_cut():
    c=pd.read_csv(P56/'go.csv').n.to_numpy()
    return int(np.searchsorted(c.cumsum(),.0367*c.sum()))
def weakcells():
    with np.load(C56/'upper.npz') as f:
        h=f['height'];b=f['active']
    y,x=np.where(h>=2)
    print('check',len(x),'Go',go_cut(),flush=True)
    sub=(np.arange(20)+.5)/20000-.0005
    count=[];start=time.time()
    cuts=[25,15,25,go_cut()]
    with rio.Env(GDAL_CACHEMAX=512*1024**2),ExitStack() as stack:
        fs=[stack.enter_context(rio.open(data.tif(k))) for k in KEYS]
        for i,j in zip(y,x):
            points=[read_strip(f,XS[j]+sub,YS[i]-sub) for f in fs]
            ok=np.stack([(q>0)&(q<256) for q in points])
            echo=np.stack([255-q.astype('i') if k<2 else q for k,q in enumerate(points)])
            lo=ok&(echo<=np.array(cuts)[:,None,None])
            n=ok.sum(0)
            one=np.sum(lo&(n==1),axis=(1,2))
            e,m=data.scales(YS[i])
            row=dict(i=i,j=j,x=XS[j],y=YS[i],active=b[i,j],height=h[i,j],seen=(n>0).sum(),multi=(n>=2).sum(),
                     all_low=((lo.sum(0)==n)&(n>0)).sum(),single=one.sum(),area=e*m*1.e-12,**dict(zip(KEYS,one)))
            count.append(row)
    t=pd.DataFrame(count)
    t.to_csv(P56/'qualified.csv.gz',float_format='%.11f',index=False,compression={'method':'gzip','mtime':0})
    print('geometric',np.sum(t.area*t.seen/400),'single',np.sum(t.area*t.single/400),time.time()-start,flush=True)
def cross():
    # Accumulate into disk centres near any nonzero cell. No terrain or sonar percentage filter for conservative upper estimates.
    t=pd.read_csv(P56/'qualified.csv.gz').query('single>0')
    near={}
    i,j=np.mgrid[-12:13,-12:13];i=i.ravel();j=j.ravel()
    for r in t.itertuples():
        e,n=data.scales(r.y)
        m=(e*.001*j)**2+(n*.001*i)**2<=(1000.5)**2
        w=r.single*r.area/400
        for u,v in zip(r.i+i[m],r.j+j[m]):
            p=int(u*len(XS)+v)
            near[p]=near.get(p,0)+w
    block=np.array(list(near))
    r=block//len(XS);c=block%len(XS)
    val=np.array(list(near.values()))
    u=XS[c];v=YS[r]
    inside=(abs((u-XC)*E)<=100000)&(abs((v-YC)*N)<=100000)
    exterior=(abs((u-XC)*E)>102000)|(abs((v-YC)*N)>102000)
    near7=np.abs(residual(u,v,6.096))<=265
    f=np.load(C56/'upper.npz')
    z=f['cov'];g=f['valid']
    summaries=[];rows=[];seen={}
    for tag,opt in [('pilot',inside),('outside',exterior),('all',np.ones_like(inside)),('outside_near',exterior&near7)]:
        a=np.where(opt,val,-np.inf)
        summaries.append(dict(group=tag,positive=opt.sum(),above1=np.sum(a>=.1),above05=np.sum(a>=.05),peak=a.max()))
        for k in range(1,31):
            idx=a.argmax()
            if a[idx]<=0:break
            x,y=u[idx],v[idx];q,t0=r[idx],c[idx]
            e,n=data.scales(y)
            mask=(e*.001*j)**2+(n*.001*i)**2<=1.e6
            ii,jj=q+i[mask],t0+j[mask]
            row=dict(group=tag,rank=k,i=q,j=t0,x=x,y=y,upper=val[idx],arc=exact(x,y,6.096),cov=z[ii,jj].mean()/4,
                     terrain=g[ii,jj].mean())
            rows.append(row)
            a[((u-x)*e)**2+((v-y)*n)**2<5000**2]=-np.inf
    d=pd.DataFrame(rows)
    d.to_csv(P56/'ranking.csv',float_format='%.8f',index=False)
    pd.DataFrame(summaries).to_csv(P56/'summary.csv',float_format='%.8f',index=False)
    print(d[(d['rank']<=6)&d.group.isin(['pilot','outside'])].round(4).to_string(index=False))
if __name__=='__main__':
    if not (C56/'upper.npz').exists():coarse()
    if 'rank' not in sys.argv:weakcells()
    cross()
