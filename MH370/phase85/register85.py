"""Read plan lines on the independent graticule of PDF page 2. Coordinates are pixel-centre indices."""
from maps85 import *
sys.path.insert(0,str(R/'phase79'))
from strip79 import sc,plane,inv
from scipy.optimize import least_squares
from pyproj import Transformer
from functools import lru_cache
@lru_cache()
def pic(i):
    path=C/f'map{i}.jpg'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==pd.read_csv(P/'mapfiles.csv').set_index('page').loc[i].sha256
    return cv2.imread(str(path)).astype('f')
def ticks2():
    a=pic(2).mean(2)
    top,bot,left,right=[np.where(c<125)[0] for c in [a[38],a[1098],a[:,46],a[:,1681]]]
    assert list(map(len,(top,bot,left,right)))==[14,14,7,8]
    rows=[]
    for side,xline,yline,minutes in [('top',top,40,np.arange(26,53,2)),('bottom',bot,1096,np.arange(26,53,2)),
            ('left',48,left,np.arange(34,47,2)),('right',1680,right,np.arange(32,47,2))]:
        for i,j,m in zip(*np.broadcast_arrays(xline,yline,minutes)):
            rows.append(dict(edge=side,u=i,v=j,axis=int(np.ndim(yline)>0),geo=94+m/60 if np.ndim(xline)>0 else -33-m/60))
    return pd.DataFrame(rows)
def fit(d,zone=46,test=-1,square=False):
    # North-up projected display; allow unequal display scale. No arbitrary rotation.
    to=Transformer.from_crs(4326,32700+zone,always_xy=True).transform
    back=Transformer.from_crs(32700+zone,4326,always_xy=True).transform
    u,v,k,a=d.u.values,d.v.values,d.axis.values,d.geo.values
    lon,lat=np.mean(a[k==0]),np.mean(a[k==1])
    e,n=to(lon,lat)
    def points(p,u,v):
        x,y,de,dn=p
        return back(x+u*de,y-v*dn)
    use=np.arange(len(a))!=test
    def error(p):
        x,y=points(p,u,v)
        return np.where(k==0,(x-a)*93000/p[2],(y-a)*111000/p[3])
    if square:
        ret=least_squares(lambda p:error(np.r_[p,p[2]])[use],[e,n,6.35],x_scale=[1e4,1e4,10])
        params=np.r_[ret.x,ret.x[2]]
    else:
        params=least_squares(lambda p:error(p)[use],[e,n,15.,15.],x_scale=[1e4,1e4,10,10]).x
    x,y,de,dn=params
    def xy(u,v):return points(params,u,v)
    def uv(lon,lat):
        a,b=to(lon,lat)
        return (a-x)/de,(y-b)/dn
    return xy,uv,error(params),params
def check(d):
    rows=[]
    for zone in [45,46,47]:
        xy,uv,err,p=fit(d,zone)
        hold=np.array([fit(d,zone,j)[2][j] for j in range(len(d))])
        rows.append(dict(zone=zone,rms=np.sqrt(np.mean(err**2)),mae=np.mean(abs(err)),maxabs=np.max(abs(err)),
                  held=np.max(abs(hold)),x0=p[0],y0=p[1],m1=p[2],m2=p[3]))
    return pd.DataFrame(rows)
def labels2():
    # Seed ordering from printed labels at y=560. All spacings are estimated, including after masking.
    # Z2L1 is drawn in green, so do not require a red detection there.
    a=pic(2)
    b,g,r=a.transpose(2,0,1)
    red=(r-np.maximum(b,g)>75)&(r>120)
    v,u=np.where(red)
    keep=(v>42)&(v<1094)&(u>50)&(u<1678)
    u,v=u[keep],v[keep]
    slot=np.rint((u-838.+1.017*(v-560))/86).astype(int)
    # Generous 40 px assignment only. Subsequent checks compare separations and interline distances.
    names=np.where(slot<0,1-2*slot,2*slot)
    xy,_,_,_=fit(ticks2())
    x,y=xy(u,v)
    s,c=sc(x,y)
    a=pd.DataFrame(dict(u=u,v=v,s=s,c=c,slot=slot,line=names))
    return a
def run():
    d=ticks2()
    d.to_csv(P/'ticks2.csv',index=False,float_format='%.10f')
    h=check(d);print(h.round(4).to_string(index=False))
    h.to_csv(P/'fit2.csv',index=False,float_format='%.9f')
    a=labels2()
    a['axis']=a.c-(4.919210+.003938*a.s)
    print(a.groupby('line').agg({'s':['min','max','size'],'axis':['min','median','max']}).round(3))
    xy,uv,_,p=fit(d)
    print('gp002',uv(94.63938237,-33.66257713))
    v=pd.read_csv(R/'phase82'/'panels.csv').query('limit==.03').copy()
    v['u'],v['v']=uv(v.x.values,v.y.values)
    print(v[['block','s','c','u','v']].round(2))
if __name__=='__main__':run()
