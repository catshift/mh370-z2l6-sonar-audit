"""Conditional arrival geometry, with linear interpolation on half-day track segments."""
from shell_match import np,pd,HOME,d
from calendar_test import get_t,SST
# Nesterov 2018 Ocean Science, p.396, assumed beach; and a central-island proxy for comparison
beaches={'StAndre':(55.67,-20.93),'island':(55.5,-21.1)}
def closest(X,Y,t,x,y,width):
    j=np.searchsorted(t,t[-1]-width)
    X=X[:,j:];Y=Y[:,j:]
    east=(X-x)*111.195*np.cos(np.deg2rad(y))
    north=(Y-y)*111.195
    # Keep observed final sample if only one remains before exit.
    dx=np.diff(east,axis=1,append=east[:,[-1]])
    dy=np.diff(north,axis=1,append=north[:,[-1]])
    dx[~np.isfinite(dx)]=0
    dy[~np.isfinite(dy)]=0
    u=np.clip(-(east*dx+north*dy)/np.maximum(dx**2+dy**2,1e-10),0,1)
    z=np.hypot(east+u*dx,north+u*dy)
    i=np.arange(len(X))
    a=np.where(np.isfinite(z),z,np.inf).argmin(axis=1)
    return t[j+a]+u[i,a]*.5,z[i,a],(east+u*dx)[i,a],(north+u*dy)[i,a]
def main():
    sea=SST()
    ref,days,obs=get_t()
    current=pd.read_csv(HOME/'by_window.csv.gz')
    detail=[]
    for model in ['proxy','fast']:
        file=np.load(HOME/f'replay_{model}.npz')
        X,Y=file['xy'].transpose(2,0,1).astype(float)
        t=file['t']
        for place,(x,y) in beaches.items():
            for width in [0,3,7,20]:
                date,z,east,north=closest(X,Y,t,x,y,width)
                i=np.flatnonzero(z<=220)
                at=date[i,None]-np.arange(154,-1,-1)
                loc=(at-t[0])*2
                a=np.floor(loc).astype(int)
                b=np.ceil(loc).astype(int)
                frac=loc-a
                xz,yz=[u[i[:,None],a]*(1-frac)+u[i[:,None],b]*frac for u in (X,Y)]
                temp=sea(at,yz,xz)
                assert np.isfinite(temp).all()
                q=pd.DataFrame(dict(model=model,id=file['id'][i],south=file['lat'][i],window=width,place=place,
                    day=date[i],east=east[i],north=north[i],km=z[i],rmse=np.mean((temp-ref)**2,axis=1)**.5,
                    anchor=np.mean((temp[:,days]-obs)**2,axis=1)**.5))
                select=current.query('window==@width and model==@model and under1')
                q['original']=q.id.isin(select.id)
                detail.append(q)
    f=pd.concat(detail,ignore_index=True)
    f.to_csv(HOME/'shore_particles.csv.gz',index=False,float_format='%.5f')
    rec=[]
    for (place,w),a in f.groupby(['place','window']):
        for radius in [10,25,50,100,150]:
            b=a[a.km<=radius]
            rec.append(dict(place=place,window=w,radius=radius,n=len(b),minimum=b.rmse.min(),n_lt1=(b.rmse<1).sum(),
                       n_anchor_lt1=(b.anchor<1).sum(),original=b.original.sum(),n_joint=((b.anchor<1)&(b.rmse<1)).sum()))
    out=pd.DataFrame(rec)
    out.to_csv(HOME/'shore.csv',index=False,float_format='%.5f')
    print(out.query("place=='StAndre' and window in (7,20)").round(2).to_string(index=False))
    print(f.query("original and window==20 and place=='StAndre'").round(2).to_string(index=False))
if __name__=='__main__':main()
