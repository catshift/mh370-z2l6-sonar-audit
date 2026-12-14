"""Fit a metric transform to each Figure 34 depiction independently; condition on known location."""
from wide import *
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
from study import scales
def ref(st,p,which):
    if which=='A':
        r=phase1(st)
        z,e,n,step=square(r[1],p['x'],p['y'],1950)
        return np.clip(z,-50,-20),e,n,step
    r=opens(st,['Tow'])['Tow']
    a=window(r,p['x'],p['y'],R=1950)
    vals,ok=strength(a,'Tow')
    e=np.arange(-1950,1951,5)
    return blur(np.where(ok,vals,np.nan),1.30),e,-e,5.
def ncc(a,b):
    k=np.isfinite(a)&np.isfinite(b)
    if k.sum()<30:return np.nan
    u,v=a[k].astype(float),b[k].astype(float)
    u-=u.mean();v-=v.mean()
    return (u*v).sum()/np.sqrt((u*u).sum()*(v*v).sum())
def predict(z,e,n,step,u,v,params):
    x0,y0,sx,sy,deg,shear=params
    t=np.deg2rad(deg);a=np.deg2rad(shear)
    x=x0+u*sx*np.cos(t)-v*sy*np.sin(t+a)
    y=y0+u*sx*np.sin(t)+v*sy*np.cos(t+a)
    return map_coordinates(z,((n[0]-y)/step,(x-e[0])/step),order=1,cval=np.nan,output=np.float64)
def fit(A,window,which,all_results,loose=False):
    j,i=np.mgrid[10:434:4,15:483:4]
    good=np.isfinite(A[j,i])
    u=i[good]-258.;v=195.-j[good];b=A[j[good],i[good]].astype(float)
    q0=all_results[(all_results.image==which)&(all_results['name'].str.startswith('HH0009'))]
    ans=[]
    for hole in [0,225,375]:
        seed=q0[q0.hole_m==min(225,hole)].iloc[0]
        # Hole radius uses the initial scale. This is a check after identification.
        dist=np.hypot(u,v)*seed.scale
        for q in ('all','SW','NW','SE','NE') if hole==225 else ('all',):
            k=dist>=hole
            if q!='all':k&=~(((u>0)==(q[1]=='E'))&((v>0)==(q[0]=='N')))
            def loss(pars):
                a=predict(*window,u[k],v[k],pars)
                return -ncc(a,b[k])
            # Start several solutions near the coarse optimum. +1 m is the native unit.
            r0=np.array([seed.dx,seed.dy,seed.scale,seed.scale,seed.deg,0.])
            diff=np.array([130,130,.65,.65,6.,6.])
            if loose:diff=np.array([190,190,1.1,1.1,18.,23.])
            expand=np.array([20.,20.,.1,.1,1.,1.])
            bounds=list(zip((r0-diff)/expand,(r0+diff)/expand))
            candidates=[]
            for dx,dy in [(0,0),(-40,-40),(40,40)]:
                start=r0.copy();start[:2]+=dx,dy
                sol=minimize(lambda w:loss(w*expand),start/expand,bounds=bounds,method='L-BFGS-B',
                             options=dict(eps=1e-4,ftol=1e-9,maxiter=70))
                candidates.append(sol.x*expand)
            win=min(candidates,key=loss)
            a=predict(*window,u,v,win)
            inner=dist<225
            params=dict(zip(('east','north','scale_x','scale_y','angle','shear'),win))
            ans.append(dict(image=which,loose=int(loose),hole=hole,omit=q,n_fitted=k.sum(),**params,
                            radius=np.hypot(*win[:2]),train=ncc(a[k],b[k]),test=ncc(a[~k],b[~k]),
                            center=ncc(a[inner],b[inner]),surround=ncc(a[~inner],b[~inner]),total=ncc(a,b)))
    return ans
def main():
    results=pd.read_csv(HOME/'plate_1200.csv')
    p=controls().query('name.str.startswith("HH0009")').to_dict('records')[0]
    out=[]
    with ExitStack() as st:
        for which,A in zip(('A','B'),templates()):
            z=ref(st,p,which)
            out.extend(fit(A,z,which,results))
            if which=='A':out.extend(fit(A,z,which,results,True))
    df=pd.DataFrame(out)
    mx,my=scales(p['y'])
    df['x']=p['x']+df.east/mx
    df['y']=p['y']+df.north/my
    df.to_csv(HOME/'plate_refined.csv',index=False,float_format='%.8f')
    print(df.drop(columns=['x','y','test']).round(3).to_string(index=False))
if __name__=='__main__':main()
