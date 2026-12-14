"""Find the missing longitude intervals of the declared corridor, independent of resolution or bathymetry."""
from ranking import *
def ends(y,r):
    # At a fixed latitude each small circle around an arc sample cuts a longitude interval.
    # The union is a single interval. Bound eligible centers by the meridional distance first.
    arc=setup()[1].data
    x=np.rad2deg(np.arctan2(arc[:,1],arc[:,0]))
    b=np.arcsin(arc[:,2]/R)
    L=np.deg2rad(y)
    u=r/R
    start=np.searchsorted(b,L-u);stop=np.searchsorted(b,L+u,'right')
    assert np.min(stop-start)>2
    A=[];B=[]
    for j in range(0,len(y),250):
        t=slice(j,j+250)
        m=L[t,None];i=start[t,None]+np.arange(max(stop[t]-start[t]))
        ok=i<stop[t,None]
        d=b[i]
        w=2*np.rad2deg(np.arcsin(np.sqrt(np.maximum(0,(np.sin(u/2)**2-np.sin(.5*(m-d))**2)/(np.cos(m)*np.cos(d))))))
        west=x[i]-w;east=x[i]+w
        assert np.all((~ok[:,1:])|((west[:,1:]<=east[:,:-1])&(west[:,:-1]<=east[:,1:])))
        A.append(np.min(np.where(ok,west,999),axis=1))
        B.append(np.max(np.where(ok,east,-999),axis=1))
    return np.concatenate(A),np.concatenate(B)
def check(N):
    out=[]
    for r in (10,20,25,30,40):
        y=-32.-(np.arange(N*7)+.5)/N
        west,east=ends(y,r*1.852)
        test=np.arange(0,len(y),max(1,N//25))
        for v in (west,east):
            assert np.max(np.abs(abs(cross(v[test],y[test]))-r))<.001
        for l,n in enumerate(NAMES):
            s=slice(l*N,(l+1)*N);x,yy,z=grid72(n)
            a=edges(x)
            km=K*K*np.cos(np.deg2rad(y[s]))/N
            area=km@(east[s]-west[s]);left=km@np.maximum(0.,a[0]-west[s]);right=km@np.maximum(0.,east[s]-a[-1])
            out.append(dict(res=N,r_nm=r,band=n,complete=area,west=left,east=right,retained=area-left-right,
               width_km=(east[s]-west[s]).mean()*(km.mean()*N/K),west_deg=west[s].min(),east_deg=east[s].max()))
    return pd.DataFrame(out)
def run():
    v=pd.concat([check(k) for k in (100,1000)])
    q=v.groupby(['res','r_nm'])[['complete','west','east','retained']].sum()
    print(q.round(3).to_string())
    print('max change',abs(q.loc[100]-q.loc[1000]).max().max())
    print('max excluded',np.round(v.query('res==1000 & r_nm==40')[['west_deg','east_deg']].agg({'west_deg':'min','east_deg':'max'}),4))
    v.to_csv(P74/'support.csv',index=False,float_format='%.9f')
if __name__=='__main__':run()
