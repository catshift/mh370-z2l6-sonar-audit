"""Decode the indexed in-document image in Fig 20 (ATSB 2017, PDF p.44).
We keep only derived cell indices and consistency measures for comparison."""
from areas import *
from PIL import Image
from io import BytesIO
def arc(s):
    a=np.array(shape(features('7thArc_SingleLine')[0]['geometry']).coords)
    a=a[a[:,1]<-5]
    if a[0,1]<a[-1,1]:a=a[::-1]
    assert np.all(np.diff(a[:,1])<0.)
    assert np.min(s)>=-a[0,1] and np.max(s)<=-a[-1,1]
    return np.interp(s,-a[:,1],a[:,0])
def normal(s):
    s=np.array(s)
    x=arc(s)
    a=GEOD.inv(arc(s+.015),-s-.015,arc(s-.015),-s+.015)[0]
    return x,a+90.
def offset(x,y):
    """Signed normal distance to nearest point on arc in nm. + outward (typically SE)."""
    x=np.asarray(x);y=np.asarray(y)
    s=-y
    for _ in range(6):
        u,n=normal(s)
        b,_,d=GEOD.inv(u,-s,x,y)
        p=(n-90)*np.pi/180.
        s=s-d*np.cos(p)*np.cos(np.deg2rad(b-n+90))/111000.
    u,n=normal(s)
    b,_,d=GEOD.inv(u,-s,x,y)
    return s,d*np.cos(np.deg2rad(b-n))/1852.
def pos(s,r):
    x,n=normal(s)
    return GEOD.fwd(x,-s,n,r*1852.)[:2]
def raw():
    log()
    with pymupdf.open(PDF) as doc:
        item=doc[43].get_images()[0]
        assert item[:6]==(116,0,970,620,8,'Indexed')
        return np.array(Image.open(BytesIO(doc.extract_image(116)['image'])).convert("RGB"))
def decode():
    a=raw()
    palette=list(dict.fromkeys(map(tuple,a[72,545:856].tolist())))
    assert len(palette)==64
    m=np.full(a.shape[:2],-1,dtype='i')
    for j,c in enumerate(palette):
        m[(a==c).all(axis=2)]=j
    # X goes 509..960 for 80..106 E, Y 120..592 for 23..46 S.
    # Half-degree longitude and one third of a degree latitude. Omit a rim at each border.
    def read(x,y,trim):
        x1,x2=np.rint(509+(np.array([x,x+.5])-80)*(960-509)/26.).astype(int)
        y1,y2=np.rint(120+(np.array([y,y+1/3])-23)*(592-120)/23.).astype(int)
        data=m[y1+trim:y2-trim,x1+trim:x2-trim]
        n=np.bincount(data[data>=0],minlength=64)
        return n.argmax(),n.max(),n.sum(),data.size
    rows=[]
    for y in np.arange(64,128)/3:
        for x in np.arange(160,210)/2:
            c,k,n,p=read(x,y,1)
            j,b,q,r=read(x,y,0)
            if k==0:
                assert b<r/3
                continue
            assert c==j and k==n,(x,y,c,k,n,p,j,b,q,r)
            rows.append(dict(cell=f'{round(y*3)}-{round(x*2)}',south=y+1/6,lon=x+.25,level=c,
                  centre=(c+.5)/64,lo=c/64,hi=(c+1)/64,clean=k,inside=p,outer_support=b/r))
    f=pd.DataFrame(rows)
    f['arc_s'],f['radial_nm']=offset(f.lon.values,-f.south.values)
    f.to_csv(ROOT/'published.csv',index=False,float_format='%.8f')
    print(len(f),f.clean.min(),f.outer_support.min(),f.level.nunique(),f.arc_s.min(),f.arc_s.max())
    print(f.groupby(np.floor(f.south)).centre.agg(['size','mean','min','max']).round(3))
    return f
if __name__=='__main__':
    f=decode()
    s,r=np.meshgrid(np.linspace(21,41,100),np.linspace(-60,60,30))
    a,b=offset(*pos(s,r));print(np.max(abs(a-s)),np.max(abs(r-b)))
