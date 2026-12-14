"""Do the blank and constant regions merge on the native raster? Morphology on 243 only."""
from ledger101 import *
from scipy.ndimage import distance_transform_edt
def window101(fs,m):
    # 4 km to each edge at 5 m spacing. All products sampled at Go pixel centres.
    src=fs['Go'];a=src.transform
    i,j=(~a)*(m.x,m.y)
    ix=int(np.floor(i))+np.arange(-830,831)
    iy=int(np.floor(j))+np.arange(-830,831)
    x=a.c+a.a*(ix+.5);y=a.f+a.e*(iy+.5)
    v=ga.readij(src,ix,iy)
    ok=np.ones_like(v,bool)
    for key,g in fs.items():
        if key!='Go':ok&=~ga.usable(ga.readxy(g,x,y))
    mx,my=ga.scales(y)
    area=abs(a.a*a.e)*mx*my*1.e-6
    return x,y,v,ok,area,mx[830]*a.a,-my[830]*a.e
def islands(a,n):
    _,q,stats,ct=cv2.connectedComponentsWithStats(a.astype('u1'),connectivity=n)
    sel=np.flatnonzero(stats[:,4]>=10)
    sel=sel[sel>0]
    return q,stats,sel
def calculate(code,block,n,width,mask,blank,x,y,area,dx,dy):
    q,stats,sel=islands(mask,n)
    out=[]
    for label in sel:
        i,j,w,h,cnt=stats[label].tolist()
        if i==0 or j==0 or i+w==len(x) or j+h==len(y):continue
        m=q[j:j+h,i:i+w]==label
        yy,xx=np.nonzero(m)
        # Only keep local objects in the preselected arc window, assigned by centroid.
        if abs((x[xx+i].mean()-x[830])*dx/(x[1]-x[0]))>3400:continue
        if abs((y[yy+j].mean()-y[830])*dy/(y[0]-y[1]))>3400:continue
        dist=distance_transform_edt(np.pad(m,1),sampling=(dy,dx))[1:-1,1:-1]-.5*np.hypot(dx,dy)
        p,b=np.unravel_index(dist.argmax(),dist.shape)
        a=area[yy+j]
        zero=blank[yy+j,xx+i]
        out.append(dict(block=block,code=code,conn=n,opening=width,n=cnt,zero=int(zero.sum()),white=int((~zero).sum()),
             x=x[b+i],y=y[p+j],cx=x[xx+i].mean(),cy=y[yy+j].mean(),area=a.sum(),zero_area=a[zero].sum(),flat_area=a[~zero].sum(),
             r=dist[p,b],disk100=a[dist[yy,xx]>=100].sum(),disk200=a[dist[yy,xx]>=200].sum()))
    return out
def run():
    meta=pd.read_csv(ROOT/'phase85'/'lookup.csv')
    out=[]
    with ga.ExitStack() as st:
        fs=ga.opens(st)
        for m in meta.itertuples():
            x,y,v,ok,area,dx,dy=window101(fs,m)
            mask0=(v==0)&ok
            masks=[('zero',0,mask0)]
            for k in [1,5,9,21]:
                w=cv2.morphologyEx((v==243).astype('u1'),cv2.MORPH_OPEN,np.ones((k,k),'u1')).astype(bool)&ok
                assert not np.any(w&(v!=243))
                masks.extend([('white',k,w),('union',k,mask0|w)])
            for conn in [4,8]:
                for code,k,mask in masks:
                    out+=calculate(code,m.block,conn,k,mask,mask0,x,y,area,dx,dy)
    d=pd.DataFrame(out)
    d['s'],d['c']=sc(d.cx.to_numpy(),d.cy.to_numpy())
    d=d[(abs(d.s-meta.s.values[d.block-1])<=2.5)&(abs(d.c-centre(d.s))<=1.1)]
    d=d.sort_values(['block','conn','code','opening','area'],ascending=[True,True,True,True,False])
    d.to_csv(P101/'components.csv.gz',index=False,float_format='%.12g',compression=dict(method='gzip',mtime=0))
    lead=d.drop_duplicates(['block','conn','code','opening'])
    lead.to_csv(P101/'largest.csv',index=False,float_format='%.12g')
    cols='block conn code opening n zero white x y area zero_area flat_area r disk100 disk200'.split()
    print(lead.query('block==2 and (opening in [0,1,9,21])')[cols].round(5).to_string(index=False))
    print(lead.query('conn==8 and (opening in [0,9])')[cols].round(4).to_string(index=False))
if __name__=='__main__':run()
