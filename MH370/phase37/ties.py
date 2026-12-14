"""Check the angular spacing against sea textures shared across screenshot pairs.
Use red windows only as object center proxies after the translation fit.
"""
from plates import *
from itertools import combinations
@lru_cache()
def records():
    q=pd.read_csv(HERE/'windows.csv')
    a=pd.read_csv(HERE/'plates.csv')[['figure','x','y','rating']]
    return {r.figure:r for r in q.merge(a,on='figure',validate='one_to_one').itertuples()}
def exclusion(r,box=55,blur=12):
    mask=np.ones((r.height,r.width),bool)
    for x,y in [(r.x0,r.y0),(r.x1,r.y1)]:
        mask[max(0,y-blur):min(r.height,y+4*r.h+65+blur),max(0,x-blur):min(r.width,x+4*r.w+34+blur)]=False
    mask[max(0,r.T-box):r.B+box,max(0,r.L-box):r.R+box]=False
    return mask
@lru_cache()
def sift(n):
    r=records()[n]
    g=cv2.cvtColor(im(r.xref),cv2.COLOR_RGB2GRAY)
    mask=exclusion(r,14,9)
    kp,des=cv2.SIFT_create(nfeatures=4000,contrastThreshold=.009).detectAndCompute(g,mask.astype('u1')*255)
    xy=np.array([k.pt for k in kp])
    return g,mask,xy,des
def origin(n):
    w=records()[n]
    return np.array([(w.L+w.R)/2,(w.T+w.B)/2])
def agreement(a,b,delta):
    v,w=sift(a),sift(b)
    dx,dy=np.rint(delta).astype(int)
    # Object-free control, additionally exclude counterpart red boxes and all printed cyan windows.
    ma=exclusion(records()[a],24,10)
    mb=exclusion(records()[b],24,10)
    x0,y0=max(-dx,0),max(-dy,0)
    x1,y1=min(ma.shape[1],mb.shape[1]-dx),min(ma.shape[0],mb.shape[0]-dy)
    if x1<=x0 or y1<=y0:return 0,np.nan
    ia=np.s_[y0:y1,x0:x1];ib=np.s_[y0+dy:y1+dy,x0+dx:x1+dx]
    ok=ma[ia]&mb[ib]
    if ok.sum()<500:return ok.sum(),np.nan
    p=cv2.Laplacian(v[0],cv2.CV_32F,ksize=3)[ia][ok]
    q=cv2.Laplacian(w[0],cv2.CV_32F,ksize=3)[ib][ok]
    return ok.sum(),np.corrcoef(p,q)[0,1]
def pair(a,b):
    g,m,x,f=sift(a);h,u,y,d=sift(b)
    match=cv2.BFMatcher().knnMatch(f,d,k=2)
    ids=[p for p,q in match if p.distance<.72*q.distance]
    z=dict(a=a,b=b,matches=len(ids))
    if not ids:return z
    px=np.array([x[k.queryIdx] for k in ids]);py=np.array([y[k.trainIdx] for k in ids])
    dif=py-px
    k,c=np.unique(np.rint(dif).astype(int),axis=0,return_counts=True)
    u0=k[c.argmax()]
    inl=np.linalg.norm(dif-u0,axis=1)<.85
    if not inl.any():return z
    z.update(inliers=int(inl.sum()),distinct=len(np.unique(px[inl].round(),axis=0)),dx=int(u0[0]),dy=int(u0[1]),
             rms=np.sqrt(((dif[inl]-u0)**2).sum(axis=1).mean()))
    if inl.sum()<4:return z
    n,r=agreement(a,b,u0)
    alt=[agreement(a,b,u0+np.array([i,j]))[1] for i,j in [(2,0),(-2,0),(0,2),(0,-2)]]
    z.update(n=n,ncc=r,offset_max=np.nanmax(alt))
    if n<500 or not np.isfinite(r) or r<.35:return z
    delta=origin(b)-origin(a)-u0
    alpha,beta=records()[a],records()[b]
    printed=np.array([beta.x-alpha.x,alpha.y-beta.y])*1e6
    z.update(screenshot_x=delta[0],screenshot_y=delta[1],printed_x=printed[0],printed_y=printed[1])
    for v in (4,5):
        z['err_px_'+str(v)]=np.linalg.norm(printed/v-delta)
    z.update(udeg=np.linalg.norm(printed)/np.linalg.norm(delta))
    return z
def run():
    z=[]
    # SIFT uses only common sea areas. First check nearby locations, plus far controls in this scene.
    ns=list(range(59,95))
    for a,b in combinations(ns,2):
        p=records()[a];q=records()[b]
        km=G.inv(p.x,p.y,q.x,q.y)[2]/1000
        if km<=1.5 or a in (60,61,62,63,68,69):
            w=pair(a,b)
            z.append(dict(distance=km,**w))
    t=pd.DataFrame(z)
    t.to_csv(HERE/'texture.csv',index=False,float_format='%.9g')
    v=t.dropna(subset=['udeg'])
    print(len(t),len(v),len(t[t.distance>1.5]),flush=True)
    print(v[['a','b','distinct','dx','dy','n','ncc','offset_max','screenshot_x','screenshot_y','printed_x','printed_y','udeg']].round(3).to_string(index=False))
    d=v.copy()
    xx=d[['screenshot_x','screenshot_y']].values
    u=d[['printed_x','printed_y']].values
    for k in (4.,5.,np.sum(xx*u)/np.sum(xx*xx)):
        print('step',k,'RMS px',np.sqrt(np.mean(((u/k-xx)**2).sum(axis=1))))
    for n in (60,61,62,63,68,69):
        print(n,'features',len(sift(n)[2]))
if __name__=='__main__':run()
