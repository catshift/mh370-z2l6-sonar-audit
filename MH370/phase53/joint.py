"""Filter by joint terrain support and then tabulate the offset from a common satellite time locus."""
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parent
sys.path[:0]=[str(BASE.parent/'phase52'),str(BASE.parent/'phase8')]
from scan52 import *
import sat
from scipy.optimize import minimize_scalar
from scipy.spatial import cKDTree
C53=BASE/'.cache';C53.mkdir(exist_ok=True)
TIME=6*3600+19*60+29.416
def residual(lon,lat,h):return sat.link(TIME,lon,lat,h,0.,0.)[0]-18400
def longitude(y,h):
    x=np.full_like(y,88.3,dtype='d')
    for _ in range(6):
        z=residual(x,y,h)
        x-=.001*z/(residual(x+.001,y,h)-z)
    assert np.max(np.abs(residual(x,y,h)))<1e-5
    return x
def exact(x,y,h):
    def g(lat):return G.inv(x,y,float(longitude(lat,h)),lat)[2]
    r=minimize_scalar(g,bounds=(y-3,y+3),method='bounded',options={'xatol':1e-10})
    return np.sign(residual(x,y,h))*r.fun/1000
def arc():
    f=C53/'arc.npy'
    if f.exists():return np.load(f)
    x,y=lattice()
    lat=np.arange(-41.,-34.99,.002)
    lon=longitude(lat,6.096)
    s=pyproj.Transformer.from_crs(4979,4978,always_xy=True)
    def transform(x,y):return np.column_stack(s.transform(x,y,np.zeros_like(y)))/1000
    tree=cKDTree(transform(lon,lat))
    d=[]
    # Estimate along WGS84 by inverse distance to discretized ECEF nearest point.
    for i in range(0,len(y),80):
        u,v=[q.ravel() for q in np.meshgrid(x,y[i:i+80])]
        k=tree.query(transform(u,v),workers=8)[1]
        z=G.inv(u,v,lon[k],lat[k])[2]*np.sign(u-longitude(y[i:i+80],6.096).repeat(len(x)))/1000
        d.append(z.reshape(-1,len(x)))
    t=np.vstack(d)
    np.save(f,t)
    return t
def main():
    a=arc()
    z=grid();x=z['x'];y=z['y']
    g=footprint(load()[1]);m=footprint(get52()[1])
    ok=g['ok']&m['ok']
    valid=area(z['valid']);nr=area(ok)
    complete=(valid>=.95*317*400)&(nr>=.8*317)
    scale=correction(y)[:,None]*.01/400
    def measure(q):return (area(q)*scale).astype('f')
    single=z['dark']-z['multi_dark']
    mask=g['both']&m['both']
    joint=measure(mask*single)
    q={'joint':joint,'either':measure((g['both']|m['both'])*ok*single),
       'arcs30':measure(g['cross']*m['cross']*single),'both_axes':measure(g['twoaxes']*m['twoaxes']*single),
       'all_dark':measure(mask*z['dark']),'dark':measure(z['dark']),'single':measure(single),
       'single_tow':measure(mask*single*(z['Tow_n']>=380)),'multi':measure(z['multi']),
       'narrow32':measure(mask*z['all32']),'valid':valid*scale,'terrain':nr/317}
    np.savez_compressed(C53/'joint.npz',joint=joint,complete=complete,mask=mask,ok=ok)
    distances=np.abs(a)
    scopes=dict(total=complete,box=complete&z['box'],outside=complete&~z['box'])
    for nm in (10,20,25):
        filt=complete&(distances<=nm*1.852)
        scopes[f'b{nm}']=filt;scopes[f'b{nm}_inner']=filt&(a<0);scopes[f'b{nm}_outer']=filt&(a>=0)
    t=[];bins=[];dense=[];details={}
    for region,filt in scopes.items():
        b=joint[filt]
        bins.append(dict(id=region,n=filt.sum(),max=b.max(),n01=(b>=.1).sum(),n02=(b>=.2).sum(),n04=(b>=.4).sum(),
                         q99=np.quantile(b,.99),q999=np.quantile(b,.999),q9999=np.quantile(b,.9999)))
        p=np.where(filt,joint,-np.inf)
        for k in range(1,11):
            i,j=np.unravel_index(np.argmax(p),p.shape)
            if p[i,j]<=0:break
            u,v=x[j],y[i]
            if (i,j) not in details:
                e=exact(u,v,6.096)
                assert abs(a[i,j]-e)<.14
                c=min([(l,G.inv(u,v,xp,yp)[2]/1000) for l,xp,yp in load_sites() if l.startswith('C')],key=lambda v:v[1])
                details[i,j]=dict(i=i,j=j,x=u,y=v,ref=c[0],near_km=c[1],box=z['box'][i,j],peer=z['plotted'][i,j],depth=z['depth'][i,j],
                    zero=exact(u,v,0.),arc20=e,arc35=exact(u,v,10.668),sample=a[i,j],bto=residual(u,v,6.096),**{key:w[i,j] for key,w in q.items()})
            row=details[i,j]
            t.append(dict(scope=region,rank=k,**row))
            s=p[max(0,i-50):i+51,max(0,j-50):j+51]
            r,l=np.ogrid[max(i-50,0):min(len(y),i+51),max(j-50,0):min(len(x),j+51)]
            s[(r-i)**2+(l-j)**2<50**2]=-np.inf
    d=pd.DataFrame(t)
    used=pd.DataFrame(details.values()).sort_values(['joint','x'],ascending=[False,True])
    used.insert(0,'tag',[f'R{j:02d}' for j in range(1,len(used)+1)])
    d=d.merge(used[['i','j','tag']],on=['i','j'])
    pd.DataFrame(bins).to_csv(BASE/'bands.csv',float_format='%.8f',index=False)
    d.to_csv(BASE/'order.csv',index=False,float_format='%.8f')
    used.to_csv(BASE/'centers.csv',float_format='%.9f',index=False)
    print(d[((d.scope=='total')|(d.scope=='b10'))&(d['rank']<=7)][['scope','rank','tag','x','y','arc20','joint','arcs30','both_axes','single','multi','near_km']].round(4).to_string(index=False))
    print(len(used),len(d))
if __name__=='__main__':main()
