"""Same water, same bathymetry, same sensor fraction and multiplicity. Change support only."""
from pathlib import Path
import sys
P=Path(__file__).resolve().parent
R=P.parent
C=P/'.cache';C.mkdir(exist_ok=True)
sys.path[:0]=[str(R/'phase49'),str(R/'phase72')]
from terrain import *
from archive72 import entry
import io,json
from scipy.ndimage import minimum_filter,gaussian_filter,uniform_filter
def pB(s,sd):return .9*np.exp(-(s/15.)**2-sd/150.)
def pC(s,tri):return .9/(1.+np.exp((s-12.)/3.5))/(1.+(tri/80.)**2)
def planes():
    table=[]
    dx,dy=data.scales(-38.)
    for deg in [0,4,6,8,10,12]:
        a=np.tan(np.deg2rad(deg))
        for along,sc in [('east',dx),('north',dy)]:
            for f in (1,2,4):
                k=.01/f;d=a*k*sc
                sd=np.sqrt(2.)*d
                tri=.75*d
                table.append(dict(angle=deg,along=along,step=k,m=k*sc,tri=tri,sd=sd,
                   b=pB(deg,sd),c=pC(deg,tri),b_fixed=pB(deg,sd*f/2),c_fixed=pC(deg,tri*f/2)))
    z=pd.DataFrame(table);z.to_csv(P/'planes.csv',index=False,float_format='%.8f')
    print(z.query("angle==8").round(3).to_string(index=False))
X=85+(np.arange(1140)+.5)*.01
Y=-32.6-(np.arange(760)+.5)*.01
def base():
    a=np.load(data.CACHE/'lattice.npz')
    assert a['x'].shape==(22800,) and a['y'].shape==(15200,)
    assert np.max(abs(a['x'].reshape(-1,20).mean(1)-X))<1.e-7
    assert np.max(abs(a['y'].reshape(-1,20).mean(1)-Y))<1.e-7
    z=a['z']
    def counts(u):return u.reshape(760,20,1140,20).sum((1,3))
    m=counts(z>0)
    k=np.array([n.bit_count() for n in range(256)],dtype='u1')
    q=counts(k[z])/np.maximum(m,1)
    return m/400,q
def depth(f,step):
    n=round(.01/step)
    x=85+(np.arange(len(X)*n)+.5)*step
    y=-32.6-(np.arange(len(Y)*n)+.5)*step
    u,_=MERC.transform(x,x*0-36.)
    _,v=MERC.transform(y*0+90.,y)
    ix=(u-f.transform.c)/150-.5
    iy=(f.transform.f-v)/150-.5
    assert min(ix)>0 and max(ix)<f.width-1 and min(iy)>0 and max(iy)<f.height-1
    out=np.empty((len(y),len(x)),'f')
    l=int(ix.min());w=int(ix.max())-l+2
    for j in range(0,len(y),96):
        win=iy[j:j+96]
        t=int(win.min());h=int(win.max())-t+2
        z=f.read(1,window=rio.windows.Window(l,t,w,h),masked=True).filled(np.nan)
        out[j:j+len(win)]=aggregate(z,win-t,ix-l,order=1)
    return out,y
def terrain84(f):
    file=C/f'g{f}.npz'
    if file.exists():return dict(np.load(file))
    with rio.open(DEPTH) as dem:z,y=depth(dem,.01/f)
    good=minimum_filter(np.isfinite(z).astype('u1'),size=5,mode='constant')>0
    z=np.nan_to_num(z)
    dx,dy=data.scales(y)
    s=np.rad2deg(np.arctan(np.hypot(np.gradient(z,axis=0)*f/(.01*dy[:,None]),np.gradient(z,axis=1)*f/(.01*dx[:,None])))).astype('f')
    # Subtract a nearby common offset before the variance computation, use 64-bit filter accumulators.
    u=z.astype('d')+4000.
    sd=np.sqrt(np.maximum(0.,uniform_filter(u*u,5)-uniform_filter(u,5)**2)).astype('f');del u
    tri=np.zeros_like(z)
    for i in [-1,0,1]:
        for j in [-1,0,1]:tri+=abs(np.roll(z,(i,j),axis=(0,1))-z)/8
    d=dict(s=s,sd=sd,tri=tri,good=good)
    np.savez_compressed(file,**d)
    return d
def project(a,f):return a.reshape(len(Y),f,len(X),f).mean((1,3))
def broadcast(a,f):return np.repeat(np.repeat(a.astype('f'),f,axis=0),f,axis=1)
def fields():
    frac,k=base()
    d=dict(seen=frac,k=k)
    for f in (1,2,4):
        t0=time.time()
        g=terrain84(f)
        good=g['good']
        d[f'ok{f}']=project(good,f)==1
        d[f's{f}']=project(g['s'],f)
        cov=broadcast(frac,f)
        mult=broadcast(np.maximum(1.,k),f)
        keep=good&(cov>=.95)
        width=3*f/2.
        den=gaussian_filter(keep.astype('f'),width)
        for name,coef in [('raw',1.),('metric',f/2.)]:
            for mode in ('b','c'):
                r=pB(g['s'],g['sd']*coef) if mode=='b' else pC(g['s'],g['tri']*coef)
                v=cov*(1.-(1.-r)**mult)
                if mode=='c':
                    blur=gaussian_filter(v*keep,width)/np.maximum(den,1.e-6)
                    v=.75*v+.25*blur
                d[f'{mode}_{name}{f}']=project(v,f)
        print(f,'seconds',round(time.time()-t0,1),flush=True)
    np.savez_compressed(C/'comparison.npz',**d)
    return d
def area():
    a,b=data.scales(Y)
    return np.broadcast_to((a*b*1.e-10)[:,None],(len(Y),len(X)))
def results(d):
    ok=(d['seen']>=.95)&d['ok1']&d['ok2']&d['ok4']
    a=area()
    total=a[ok].sum()
    rows=[]
    for mode in ('b','c'):
        p=d[f'{mode}_raw2']
        ref=(p<=.5)&ok
        for name in ('raw','metric'):
            for f in (4,2,1):
                v=d[f'{mode}_{name}{f}']
                m=(v<=.5)&ok
                rows.append(dict(mode=mode,units=name,step=.01/f,n=ok.sum(),area=total,
                   clear=(a[ok]*v[ok]).sum(),under50=a[m].sum(),shared=a[ref&m].sum(),
                   jaccard=a[ref&m].sum()/a[ref|m].sum(),delta=(a[ok]*abs(v[ok]-p[ok])).sum()/total))
    z=pd.DataFrame(rows)
    print(z.round(4).to_string(index=False))
    z.to_csv(P/'sensitivity.csv',index=False,float_format='%.7f')
if __name__=='__main__':
    planes()
    results(fields())
