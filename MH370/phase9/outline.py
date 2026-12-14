"""Compare CSIRO's drawn outlines against GA daily polygon boundaries without colour overlays."""
from grid import *
from scipy.spatial import cKDTree
from scipy.ndimage import maximum_filter
def xy(lon,lat):
    return np.column_stack([29+(lon-80)*451./26.,120+(-lat-23)*472./23.])
def inverse(x,y):
    return np.column_stack([80+(x-29)*26./451.,-23-(y-120)*23./472.])
def valid(x,y):
    return (x>35)&(x<474)&(y>33)&(y<585)&~((x>221)&(x<288)&(y>365)&(y<443))
def black():
    b=raw()
    y,x=np.where((b[:,:490]==0).all(2))
    i=valid(x,y)
    return np.column_stack([x[i],y[i]])
def boundaries():
    points=[]
    for d,row in parts().items():
        for fid,k,g in row:
            arr=np.array(sh.segmentize(g,.008).exterior.coords)
            x,y=xy(*arr.T).T
            t=valid(x,y)
            points.append(np.column_stack([np.full(t.sum(),d),np.full(t.sum(),fid),x[t],y[t]]))
    return np.concatenate(points)
def calc():
    img=raw()
    a=black();b=boundaries()
    T=cKDTree(b[:,2:]);U=cKDTree(a)
    d1,i=T.query(a);d2,j=U.query(b[:,2:])
    active=(img[np.rint(b[:,3]).astype(int),np.rint(b[:,2]).astype(int)]==255).all(axis=1)|(d2<.72)
    print('all',len(a),np.round(np.quantile(d1,[.25,.5,.75,.9,.95,.99,1]),2),np.round(np.quantile(d2,[.25,.5,.75,.9,.95,.99,1]),2))
    tbl=[]
    x,y=inverse(*a.T).T
    for d in np.unique(b[:,0]):
        k=b[:,0]==d
        t=k&active
        tbl.append(dict(day=int(d),n=k.sum(),support=(d2[k]<=1.5).mean(),clear=t.sum(),visible=(d2[t]<=1.5).mean(),within3=(d2[t]<=3.).mean(),
                        q90=np.quantile(d2[t],.9),q95=np.quantile(d2[t],.95)))
    g=pd.DataFrame(tbl)
    g.to_csv(ROOT/'outlines.csv',index=False,float_format='%.6f')
    print(g.nsmallest(6,'visible').round(3).to_string(index=False))
    for start,end in [(18.,22.),(22.,26.),(26.,32.5),(32.5,35.),(35.,43.),(43.,46.)]:
        t=(-y>=start)&(-y<end)
        print(start,end,t.sum(),(d1[t]<=1.5).mean().round(3),sum(d1[t]>3))
    return a,b,d1,d2,active
def preview(a,b,d1,d2,active):
    import matplotlib.pyplot as plt
    f,ax=plt.subplots(figsize=(7,8))
    ax.set_aspect('equal')
    ax.scatter(*b[:,2:].T,c='#a5c4cb',s=1)
    ax.scatter(*a.T,c=np.where(d1>2.5,'red','black'),s=1.7)
    ax.set_xlim(25,485);ax.set_ylim(592,26)
    f.tight_layout()
    f.savefig(CACHE/'line_test.png',dpi=115);plt.close(f)
if __name__=='__main__':preview(*calc())
