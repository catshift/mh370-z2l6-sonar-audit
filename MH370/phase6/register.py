"""Register Figure 34A against MBES without requiring the location of the ship.
Use the 2017 version of the Australian investigation report (440 pages incl. appendices).
All coordinates for figure templates are relative to the embedded JPEG.
"""
import hashlib
import pymupdf as fitz
from scipy.spatial import cKDTree
from geodata import *
from study import controls,cv2
cv2.setNumThreads(1)
def plate():
    pdf=HOME.parent/'tmp'/'pdfs'/'ops-archived.pdf'
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='bb6ccea27d83d42caeaea2dfaad9c8b0b8e9e12c7e75c103fbf0e09628509bf3'
    with fitz.open(pdf) as f:
        a=cv2.imdecode(np.frombuffer(f.extract_image(166)['image'],'u1'),cv2.IMREAD_COLOR)
    assert a.shape[:2]==(445,1501),a.shape
    return a
def rgb_decode(a):
    colors=np.median(a[301:369,371:382],axis=1)
    diff,c=cKDTree(colors).query(a.reshape(-1,3))
    y,x=np.indices(a.shape[:2])
    good=(x>16)&(x<472)&(y>12)&(y<433)&((x<354)|(y<269))&((x>70)|(y<377))
    good&=diff.reshape(good.shape)<120
    z=-20-30*c.reshape(good.shape)/67
    return np.where(good,z,np.nan).astype('f')
def blur(a,s):
    ok=np.isfinite(a)
    def b(z):return cv2.GaussianBlur(z.astype('f'),(0,0),s,borderType=cv2.BORDER_CONSTANT)
    wt=b(ok)
    return np.where(wt>.60,b(np.nan_to_num(a))/np.maximum(wt,.1),np.nan)
def sample(A,step,scale,angle,h=34,center=(258,195)):
    # angle positive counter-clockwise in local east-north coordinates
    j,i=np.mgrid[-h:h+1,-h:h+1];r=np.deg2rad(angle);c,s=np.cos(r),np.sin(r)
    x=(c*i-s*j)*step/scale+center[0]
    y=(s*i+c*j)*step/scale+center[1]
    return cv2.remap(A,x.astype('f'),y.astype('f'),cv2.INTER_LINEAR,borderMode=cv2.BORDER_CONSTANT,borderValue=np.nan)
def corr(z,t,minshare=.8):
    v=np.isfinite(z).astype('f')
    w=np.isfinite(t).astype('f')
    if w.sum()<25:return np.full((z.shape[0]-t.shape[0]+1,z.shape[1]-t.shape[1]+1),np.nan)
    a=np.nan_to_num(z).astype('f')
    b=np.nan_to_num(t).astype('f')
    # Pairwise valid pixels for each offset. Center the range first for float32 precision.
    a-=v*(a.sum()/max(v.sum(),1))
    b-=w*(b.sum()/w.sum())
    f=lambda x,y:cv2.matchTemplate(x,y,cv2.TM_CCORR)
    n=f(v,w)
    m=np.maximum(n,1.)
    za=f(a,w);tb=f(v,b)
    cov=f(a,b)-za*tb/m
    va=f(a*a,w)-za*za/m
    vb=f(v,b*b)-tb*tb/m
    ok=(n>=minshare*w.sum())&(va>1e-5*m)&(vb>1e-5*m)
    return np.where(ok,cov/np.sqrt(np.maximum(va*vb,.001)),np.nan)
def match(A,z,e,n,step,centers=((0,0),),scales=None,angles=None,maxoff=215,holes=(225,0),h=34):
    if scales is None:scales=np.arange(2.2,3.401,.1)
    if angles is None:angles=np.arange(-6,6.01,2.)
    choices=[]
    for i,(u,v) in enumerate(centers):
        dx=e[h:-h]-u;dy=n[h:-h]-v
        ii,jj=np.where(np.hypot(dx[None,:],dy[:,None])<=maxoff)
        choices.append((i,u,v,ii,jj,dx[jj],dy[ii]))
    j,i=np.mgrid[-h:h+1,-h:h+1];D=np.hypot(j,i)*step
    best={}
    for scale in scales:
        for angle in angles:
            templ=sample(A,step,scale,angle,h)
            for hole in holes:
                t=np.where(D>=hole,templ,np.nan)
                scores=corr(z,t)
                for k,x,y,ii,jj,u,v in choices:
                    q=scores[ii,jj]
                    if not np.isfinite(q).any(): continue
                    m=np.nanargmax(q);slot=(hole,k)
                    if slot not in best or q[m]>best[slot]['ncc']:
                        best[slot]=dict(hole_m=hole,k=k,east=x,north=y,ncc=float(q[m]),dx=u[m],dy=v[m],scale=scale,deg=angle)
    return list(best.values())
def register(A):
    out=[]
    with ExitStack() as st:
        r=phase1(st)
        for p in controls().query('origin!="museum"').itertuples():
            z,e,n,step=square(r[1],p.x,p.y,1300)
            data=match(A,np.clip(z,-50.,-20.),e,n,step)
            for a in data: out.append(dict(name=p.name,x=p.x,y=p.y,**a))
    frame=pd.DataFrame(out)
    frame['rank']=frame.groupby('hole_m').ncc.rank(ascending=False,method='first').astype(int)
    frame.to_csv(HOME/'plate_a.csv',index=False,float_format='%.7f')
    print(frame.query('rank<=5').sort_values(['hole_m','rank']).round(3).to_string(index=False))
    return frame
if __name__=='__main__':
    a=plate()
    A=blur(rgb_decode(a),2.35)
    register(A)
