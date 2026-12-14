"""Read the week-by-week color history at two fixed line segments.
Registration and color axes are separated. Geographic distances in equal-area km.
"""
from registration import *
from known import o,base,sh
@lru_cache(None)
def warp(n):
    a=pd.read_csv(ROOT/'warps.csv')
    return a.loc[a.n==n,[f'w{i}' for i in range(6)]].to_numpy()[0].reshape(2,3)
@lru_cache(None)
def geo(n,cm=93):
    return warp(n)@np.vstack([basefit(cm),[0.,0.,1.]])
def to_pixels(xy,n):
    ll=np.column_stack(base.ll(*np.asarray(xy).reshape(-1,2).T))
    return move(cart(ll),geo(n)).reshape(np.shape(xy))
def to_ground(uv,n):
    g=geo(n)
    x=(np.asarray(uv).reshape(-1,2)-g[:,2])@np.linalg.inv(g[:,:2]).T
    ll=proj(93).transform(*x.T,direction='INVERSE')
    return np.column_stack(base.xy(*ll)).reshape(np.shape(uv))
def sample_pixels(v,p,order=1):
    return np.stack([map_coordinates(a,p[...,::-1].reshape(-1,2).T,order=order,output=float,cval=np.nan).reshape(p.shape[:-1])
               for a in v.transpose(2,0,1)],axis=-1)
def sample(n,p):
    return sample_pixels(pic(n),to_pixels(p,n))
def prism(k,model='terrain'):
    p,q=np.asarray(o.shape('slash'+k,model).coords)
    e=(q-p)/np.linalg.norm(q-p)
    return (p+q)*.5,e,np.array([e[1],-e[0]]),np.linalg.norm(q-p)
def grid(k,x,y,model='terrain'):
    center,e,v,_=prism(k,model)
    return center+x[...,None]*e+y[...,None]*v
def tone(p,key):
    if key=='R':return p[...,0]
    if key=='gray':return p.mean(-1)
    if key=='main':u=np.array([66,107,145]);v=np.array([168,206,194])
    if key=='light':u=np.array([89,140,169]);v=np.array([168,206,194])
    return (p-u)@(v-u)/np.sum((v-u)**2)
def profile(k='B',model='terrain'):
    # y positive SE, x along NE. Fixed sections, variable-width median profiles.
    y=np.arange(-120,121)/10.
    x=np.arange(-40,41)/100.
    xy=grid(k,x[:,None]*prism(k,model)[3],y[None,:],model)
    v=to_pixels(xy,10)
    return x,y,np.array([sample_pixels(pic(n),move(v,warp(n)))for n in range(1,19)])
def detect(z,y,early):
    a=np.interp
    offset=(y>=-4.)&(y<=4.)
    # Front is first 50% crossing nearest target in the central segment.
    # After front passes it becomes a local minimum. Report both at all times.
    j=np.where((z[1:]<=.50)&(z[:-1]>.50))[0]
    if len(j):
        val=y[j]+.1*(z[j]-.50)/(z[j]-z[j+1])
        v=val[np.argmin(abs(val))]
    else:v=np.nan
    cen=np.argmin(z[offset]);pos=y[offset][cen]
    left=np.median(z[(y>=pos-3.5)&(y<pos-1.5)])
    right=np.median(z[(y>pos+1.5)&(y<=pos+3.5)])
    depth=(left+right)*.5-z[offset][cen]
    return dict(cross_km=v,minimum=z[offset][cen],position=pos,depth=depth,left=left,right=right,
        NW=a(-3,y,z),center=a(0,y,z),SE=a(3,y,z))
def main():
    rows=[];prof=[]
    for k in 'AB':
        for model in o.models2():
            x,y,D=profile(k,model)
            for frac in [.4,.6,.8]:
                good=abs(x)<=frac*.5+1.e-6
                for key in ['main','light','gray','R']:
                    z=tone(D[:,good],key)
                    if key=='gray':z=(z-106.)/(189.-106.)
                    if key=='R':z=(z-66.)/(168.-66.)
                    for n,g in enumerate(z,1):
                        p=np.median(g,axis=0)
                        info=dict(k=k,model=model,fraction=frac,key=key,n=n)
                        rows.append({**info,**detect(p,y,n<6)})
                        if frac==.6 and key=='main':
                            prof.append(pd.DataFrame(dict(**info,y=y,value=p,low=np.quantile(g,.1,axis=0),high=np.quantile(g,.9,axis=0))))
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'edge_tests.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    b=a.query("key=='main' and fraction==.6 and model=='terrain'")
    b.to_csv(ROOT/'fronts.csv',index=False,float_format='%.6f')
    pd.concat(prof,ignore_index=True).to_csv(ROOT/'strips.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    print(b.query('n<=11 or n==18')[['k','n','cross_km','position','minimum','depth','NW','center','SE']].round(2).to_string(index=False))
if __name__=='__main__':main()
