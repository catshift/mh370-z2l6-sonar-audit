"""B0013, two nearby streaks in the display. No inference of true fish path or survey acceptance."""
from cells76 import *
sys.path.insert(0,str(ROOT/'phase79'))
import strip79 as st
from scipy.ndimage import distance_transform_edt
from pyproj import Geod
G=Geod(ellps='WGS84')
X,Y=93.558875,-34.669225
MX,MY=dense.scales(Y)
S,C=st.sc(X,Y)
BEARING=G.inv(X,Y,*st.inv(*st.plane(S+.1,C)))[0]
def rotate(x,y):
    a=np.deg2rad(BEARING)
    return np.sin(a)*x+np.cos(a)*y,np.cos(a)*x-np.sin(a)*y
def area():
    p=np.load(C76/'map2.npz')
    j,i=np.where(p['z']==669121)
    v=(p['x'][i]-X)*MX;u=(p['y'][j]-Y)*MY
    return rotate(v,u)
def native():
    s=np.arange(-3100,3101,5)
    c=np.arange(-2500,2501,5)
    e,n=rotate(s[None,:],c[:,None])
    x=X+e/MX;y=Y+n/MY
    with rio.open(dense.tif('Go')) as f:
        i,j=(~f.transform)*(x,y);i=i.astype(int);j=j.astype(int)
        z=dense.readij(f,np.arange(i.min(),i.max()+1),np.arange(j.min(),j.max()+1))[j-j.min(),i-i.min()]
    np.savez_compressed(C76/'strip.npz',s=s,c=c,z=z)
    rows=[]
    for a in np.arange(-3000,3000,500):
        m=z[:,(s>=a)&(s<a+500)]
        for name,pos in [('NW',-550),('SE',1000)]:
            idx=np.where(abs(c-pos)<=125)[0]
            # Narrow row of dropouts or bright central line across the independently read display.
            f0=(m==0).mean(1)
            f1=(m>=239).mean(1)
            k=idx[np.argmax(f0[idx])]
            rows.append(dict(start=a,side=name,mid=pos,strong=c[k],blank=f0[k],bright=f1[k],brightness=m[k].mean()))
    t=pd.DataFrame(rows);t.to_csv(P76/'stripes.csv',index=False,float_format='%.6f')
    print('center/angle',S,C,BEARING)
    print(t.pivot(index='start',columns='side',values=['strong','blank']).round(3))
def boundary():
    d=pd.read_csv(ROOT/'phase6'/'void_audit.csv').query('Go_ring>.10')
    x,y,r,p,a=mesh(0,True)
    rows=[]
    with rio.open(dense.tif('Go')) as f:
        for t in d.itertuples():
            g=r[p==t.code];j,b,h=g.T
            l=b.min()-55;rr=h.max()+56;n=j.min()-55;m=j.max()+56
            # mask true indices on the common grid. Classify the *nearest native cells* next to this component.
            region=np.zeros((m-n,rr-l),bool)
            for u,i,k in g:region[u-n,i-l:k-l+1]=True
            assert region.sum()==t.cells
            z=dense.readxy(f,x[l:rr],y[n:m])
            assert not z[region].any()
            mx,my=dense.scales(t.y)
            dist=distance_transform_edt(~region,sampling=(my*dense.step,mx*dense.step))
            for i,k in [(0,8),(8,20),(20,50),(50,100),(100,200)]:
                mask=(dist>i)&(dist<=k)
                values=z[mask];u=values[values>0];assert len(u)
                rows.append(dict(id=t.id,lo=i,hi=k,n=len(values),zeros=(values==0).mean(),one=(u==1).mean(),le3=(u<=3).mean(),
                        le10=(u<=10).mean(),med=np.median(u),mean=np.mean(u),q90=np.percentile(u,90),flat=(u==243).mean()))
    t=pd.DataFrame(rows)
    t.to_csv(P76/'rings.csv',index=False,float_format='%.8f')
    print(t[t.id.isin(['B0006','B0013','B0011'])][['id','hi','zeros','one','le3','le10','med','mean','flat']].round(3).to_string(index=False))
    print(t.query('hi==8').sort_values('le3',ascending=False).head(9)[['id','le3','med']])
def horizon(path,object_height):
    t=np.arange(1,path.shape[1]-1)/(path.shape[1]-1)
    a=path[:,0]+object_height
    return ((path[:,1:-1]-a[:,None])/t).max(axis=1)+a-path[:,-1]
def test():
    for h in (0,2,5):
        assert np.max(horizon(np.broadcast_to(np.linspace(10,55,81),(2,81)),h))<=1e-8
        data=np.zeros((3,81));data[:,40]=60
        assert np.allclose(horizon(data,h),120-h)
def move(s,c,x0,angle,layer,n=80):
    # Orthogonal projection to a straight line rotated about its crossing with s=0.
    a=np.deg2rad(angle)
    u=(c-x0)*np.cos(a)+s*np.sin(a)
    r=np.linspace(0,1,n+1)[None,:]*u[:,None]
    e,v=rotate(s[:,None]-r*np.sin(a),c[:,None]-r*np.cos(a))
    x,y,z=layer
    q=sampleg(X+e/MX,Y+v/MY,x,y,z)
    return abs(u),q
def run():
    test();native();boundary()
    s,c=area()
    t=next(t for t in locate().itertuples() if t.rank==2)
    rows=[];centres=[];cross=[]
    keep=np.arange(len(s))%11==0
    ss=np.r_[0.,s[keep]];cc=np.r_[0.,c[keep]]
    for name,x,y,z in terrain(t):
        layer=(x,y,z)
        cc0=np.arange(-1800.,1801.,5)
        u,v=rotate(0.,cc0)
        alt=sampleg(X+u/MX,Y+v/MY,*layer)
        cross.append(pd.DataFrame(dict(layer=name,d=cc0,z=alt)))
        for off in [-100,0,100]:
            for turn in [-3,0,3]:
                selection=(off==0 and turn==0)
                for steps in ([80,160] if selection else [80]):
                    a,b=(np.r_[0.,s],np.r_[0.,c]) if selection else (ss,cc)
                    d,h=move(a,b,-550.+off,turn,layer,steps)
                    w,r=move(a,b,1000.+off,turn,layer,steps)
                    for obj in (0.,2.,5.):
                        L=horizon(h,obj);R=horizon(r,obj)
                        assert np.isfinite(L).all() and np.isfinite(R).all()
                        base=dict(layer=name,steps=steps,off=off,turn=turn,obj=obj)
                        centres.append(dict(**base,d1=d[0],d2=w[0],h1=L[0],h2=R[0],z=h[0,0],z1=h[0,-1],z2=r[0,-1]))
                        for limit in (1000,1100):
                            for height in (50,100,150):
                                m1=(d[1:]<=limit);m2=(w[1:]<=limit)
                                l=(L[1:]>height);j=(R[1:]>height)
                                ok=m1|m2
                                no=ok&(l|~m1)&(j|~m2)
                                rows.append(dict(**base,limit=limit,height=height,n=len(ok),outside=(~ok).sum(),both=(m1&m2).sum(),
                                     blocked=no.sum(),NW=(l&m1).sum(),SE=(j&m2).sum(),clear=ok.sum()-no.sum(),bothblocked=(l&j&m1&m2).sum()))
    a=pd.DataFrame(rows)
    a.to_csv(P76/'rays.csv',index=False,float_format='%.6f')
    d=pd.DataFrame(centres)
    d.to_csv(P76/'centres.csv',index=False,float_format='%.7f')
    pd.concat(cross).to_csv(P76/'cross.csv',index=False,float_format='%.7f')
    print(d.query("off==0 & turn==0 & steps==80 & obj==2").round(3).to_string(index=False))
    print(a.query("off==0 & turn==0 & steps==80 & obj==2 & limit==1000").to_string(index=False))
if __name__=='__main__':run()
