"""Independently generate the seven audit masks and reproduce only the stated checks."""
from source72 import *
from scipy.ndimage import distance_transform_edt as edt, label,binary_closing
from functools import lru_cache
from pyproj import Transformer
def meta():
    return json.loads(entry(22,'arc7_unblinded_audit.json'))
def scale(y):
    t=np.radians(y)
    return 111412.84*np.cos(t)-93.5*np.cos(3*t),111132.92-559.82*np.cos(2*t)+1.175*np.cos(4*t)
@lru_cache()
def image(i,j,mode='numeric'):
    f=C72/f'L10R{j}C{i}.png'
    if not f.exists():raise FileNotFoundError(str(f))
    if f.stat().st_size==0:return np.zeros((256,256),bool)
    im=Image.open(f)
    if mode=='alpha' or im.mode=='RGBA':return np.array(im.convert('RGBA'))[:,:,3]>0
    assert im.mode=='P'
    return np.asarray(im)>0
def composite(a,b,mode='numeric'):
    # Source zoom-10 addresses, sampled once for each destination pixel.
    block=np.zeros((len(b),len(a)),bool)
    for tx in np.unique(a//256):
        i=np.flatnonzero(a//256==tx)
        for ty in np.unique(b//256):
            j=np.flatnonzero(b//256==ty)
            block[np.ix_(j,i)]=image(tx,ty,mode)[np.ix_(b[j]%256,a[i]%256)]
    return block
def close72(mask,r):
    # Euclidean dilation by a closed disk and erosion by the same disk.
    p=np.pad(mask,2*r,mode='edge')
    expanded=edt(~p)<=r
    result=edt(expanded)>r
    return (result[2*r:-2*r,2*r:-2*r]|mask)
def arc22(x,y):
    # Parameters in the study being replicated, NOT the ephemeris used in the flight bounds.
    ece=Transformer.from_crs(4979,4978,always_xy=True)
    S=np.array(ece.transform(64.535,-1.646,35794000.))
    R=np.linalg.norm(S-ece.transform(93.,-34.7,0.))
    X,Y=np.meshgrid(x,y)
    u,v,w=ece.transform(X,Y,np.zeros_like(X))
    a,b,c=S[0]-u,S[1]-v,S[2]-w
    q=np.sqrt(a*a+b*b+c*c);L=np.deg2rad(X);B=np.deg2rad(Y)
    angle=((a*np.cos(L)+b*np.sin(L))*np.cos(B)+c*np.sin(B))/q
    return (q-R)*.001/np.sqrt(1-angle**2)
def exterior(mask,eight=False):
    cc,k=label(~mask,structure=np.ones((3,3)) if eight else None)
    return np.isin(cc,np.unique(np.r_[cc[0],cc[-1],cc[:,0],cc[:,-1]]))&~mask
def process(n):
    x,y,z=grid72(n)
    a,b=px(x,y)
    cov=composite(a,b);alt=composite(a,b,'alpha')
    with rio.open(C72/(n+'.tif')) as f:
        t=f.transform
        out=C72/(n+'_mask.tif')
        with rio.open(out,'w',driver='GTiff',count=1,width=len(x),height=len(y),dtype='uint8',crs=f.crs,transform=t,compress='deflate') as w:w.write(cov.astype('u1'),1)
    digest=sha(out.read_bytes())
    arc=arc22(x,y)
    keep=np.isfinite(z)&(np.abs(arc)<=40)
    dx,dy=scale(y.mean());q=max(dx*t.a,dy*abs(t.e))
    f,g=scale(y);area=np.broadcast_to((abs(t.a*t.e)*f*g*1.e-6)[:,None],cov.shape)
    measure=lambda flag:area[flag&keep].sum()
    fine=[]
    outer=exterior(cov);diagonal=exterior(cov,True)
    for radius in [500,1000,2000,3000,4000,5000,6000,8000]:
        rad=round(radius/q)
        full=close72(cov,rad)
        h=full&~cov
        if radius==4000:
            # Independent, intentionally literal disk check at the published aperture.
            ii,jj=np.ogrid[-rad:rad+1,-rad:rad+1]
            pad=np.pad(cov,rad,mode='edge')
            assert np.array_equal(full,binary_closing(pad,structure=ii**2+jj**2<=rad*rad)[rad:-rad,rad:-rad]|cov)
            main=h
        fine.append(dict(name=n,radius=radius,pixels=rad,missing=measure(h),
                  open4=measure(h&outer),open8=measure(h&diagonal),inside4=measure(h&~outer)))
    np.savez_compressed(C72/(n+'_check.npz'),x=x,y=y,cov=cov,alt=alt,arc=arc,keep=keep,area=area,miss=main,outer=outer)
    r=next(v for v in meta()['sectors'] if v['sector']==n)
    ans=dict(name=n,sha=digest,equal=digest==PROV['mosaic_5m_masks'][n]['sha256'],changed_alpha=(cov!=alt).sum(),
       spacing=q,band=measure(keep),expected_band=r['corridor_area_km2'],covered=measure(cov),expected_cov=r['phase2_covered_km2'],
       missing=measure(main),expected=r['phase2_interior_holiday_km2'],open4=measure(main&outer),inner4=measure(main&~outer))
    print(n,ans['equal'],np.round([ans['missing'],ans['expected'],ans['open4'],ans['inner4']],3),flush=True)
    return ans,fine
def run():
    output=[process(n) for n in NAMES]
    a=pd.DataFrame([v for v,h in output]);b=pd.DataFrame([r for v,h in output for r in h])
    a.to_csv(P72/'replayed.csv',index=False,float_format='%.8f')
    b.to_csv(P72/'radii.csv',index=False,float_format='%.8f')
    print(a[['band','covered','missing','open4','inner4','changed_alpha']].sum().round(3))
    for k,m in [('band','expected_band'),('covered','expected_cov'),('missing','expected')]:
        assert abs(a[k]-a[m]).max()<.051
if __name__=='__main__':run()
