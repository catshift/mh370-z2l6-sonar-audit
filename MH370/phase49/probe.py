"""Check published coordinates against chart axes. Infer only relative shading where unobscured."""
from terrain import *
from PIL import Image
from scipy.spatial import cKDTree
from pyproj import Geod
import cv2,json
G=Geod(ellps='WGS84')
def page():
    return np.asarray(Image.open(CACHE/'mh370x-chart-massif.body').convert('RGB'))
def forward(x,y):return 266.5+(x-87.8)*1135.,301.5+(-y-37.6)*1440.0
def inverse(i,j):return 87.8+(i-266.5)/1135.,-37.6-(j-301.5)/1440.
def in_box(x,y):return (x>=88)&(x<=88.6)&(y>=-38.25)&(y<=-37.7)
def centers(im):
    r,g,b=np.moveaxis(im.astype(float),2,0)
    ok=(b>150)&(b-r>60)&(b-g>38)
    _,_,stats,last=cv2.connectedComponentsWithStats(ok.astype('uint8'))
    q=last[(stats[:,4]>190)&(stats[:,4]<840)]
    assert len(q)==9
    return q[np.argsort(q[:,1])]
def box_sites():
    im=page()
    c=centers(im)
    mat=[[653,1137],[948,489],[1050,633],[539,993]]
    q=pd.read_csv(HERE.parent/'phase32'/'crosswalk.csv')
    rows=[]
    for (label,x,y),(u,v) in zip(load_sites(),np.vstack([mat,c])):
        px,py=forward(x,y)
        xx,yy=inverse(u,v)
        z=dict(label=label,lon=x,lat=y,in_bounds=in_box(x,y),px=u,py=v,dx=px-u,dy=py-v,chart_err_m=G.inv(x,y,xx,yy)[2])
        if label.startswith('C'):
            r=q.loc[(q.lon-x).abs().idxmin()]
            assert abs(r.lat-y)<1e-6
            z.update(ref=r.ref,kind=r.kind,block=r.block,ping=r.ping,file=r.file,matches=r.matches)
        rows.append(z)
    d=pd.DataFrame(rows)
    d.to_csv(HERE/'sites.csv',index=False,float_format='%.9f')
    return d
def rectangle():
    # Break latitude parallels into short edges so the WGS84 surface area follows the reported box.
    x=np.linspace(88.,88.6,301)
    total=abs(G.polygon_area_perimeter(np.r_[x,x[::-1]],np.repeat([-37.7,-38.25],301))[0])/1e6
    return total
@lru_cache()
def lut():
    z=page()[366:1391,1613:1650,:]
    rgb=np.median(z,axis=1)
    v=1-(np.arange(len(rgb))+2)/1028
    return cKDTree(rgb),v
def mapped():
    image=page()
    x,y=lattice()
    i,j=forward(x,y)
    valid_x=(i>=212)&(i<1571)
    valid_y=(j>=160)&(j<1596)
    ii=np.rint(i).astype(int);jj=np.rint(j).astype(int)
    d=np.full((len(j),len(i)),np.nan,'f')
    pix=image[np.ix_(jj[valid_y],ii[valid_x])]
    tree,value=lut()
    dist,k=tree.query(pix.reshape(-1,3))
    recovered=np.where(dist<=10,value[k]**2,np.nan).reshape(pix.shape[:2])
    # Contact and target marks are not valid field estimates.
    rows,cols=np.ogrid[:len(j),:len(i)]
    d[valid_y[:,None]&valid_x[None,:]]=recovered.ravel()
    for lab,x0,y0 in load_sites():
        u,v=forward(x0,y0)
        if lab.startswith('C'):
            d[(i[None,:]-u)**2+(j[:,None]-v)**2<25**2]=np.nan
        else:
            # Circle around the site and label in its centre
            d[(i[None,:]-u)**2+(j[:,None]-v)**2<38**2]=np.nan
    return d,valid_y[:,None]&valid_x[None,:]
if __name__=='__main__':
    d=box_sites()
    print(d[['label','dx','dy','chart_err_m','in_bounds','ref']].round(2).to_string(index=False))
    print('box',rectangle())
    m,t=mapped()
    print('mapped fraction',np.isfinite(m).sum()/t.sum(),np.nanpercentile(m,[10,50,75,90,95,99,100]))
