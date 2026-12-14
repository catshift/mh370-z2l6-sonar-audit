"""Digitize GA March 2022 plots. Centroids and lines are estimates, not survey coordinates."""
from review import *
from pyproj import Geod
GEOD=Geod(ellps='WGS84')
center=95.3,-33.177
def point(n,u,v,reg,prefix,kind,label=''):
    x,y=reg(u,v)
    return dict(id=f'{prefix}{n:02d}',u=u,v=v,x=x,y=y,kind=kind,label=label,
                from_center_nm=GEOD.inv(*center,x,y)[2]/1852.)
def centroids(figure):
    b,g,r=[k.astype('i2') for k in cv2.split(cv2.imread(str(CACHE/f'map{figure}.jpeg')))]
    if figure==2:z=(r-b>110)&(g-b>110)&(g>155)
    else:z=(r-g>40)&(b-g>40)&(r>130)
    _,_,d,c=cv2.connectedComponentsWithStats(z.astype('u1'))
    for j,(u,v,w,h,n) in enumerate(d):
        if figure==2 and u>270 and h<=11 and w<=11 and n>50:yield c[j]
        if figure==3 and (u<1009 or v<500) and 4<=n<150:yield c[j]
def markers():
    _,reg,_=fit(2)
    # The yellow contacts are numbered by distance to the proposal. Cross-checked against labels.
    a=list(centroids(2))
    bydistance=sorted(a,key=lambda k:np.hypot(k[0]-800,k[1]-437))
    assert len(a)==11
    names='Z2L8N Z2L2S Z2L14S Z2L5S Z2L24 Z2L28S Z2L24 Z2L2S Z2L24N Z2L8N Z2L19N'.split()
    pts=[]
    for i,(u,v) in enumerate(bydistance,1):
        pts.append(point(i,u,v,reg,'GA_','human' if i in [3,4,11] else 'geo',names[i-1]))
    _,reg,_=fit(3)
    missing=list(centroids(3))
    assert len(missing)==11
    for i,(u,v) in enumerate(missing,1):pts.append(point(i,u,v,reg,'P','pink'))
    for i,(u,v,c) in enumerate([(571.5,437,'shadow'),(874,341,'low_pd'),(416,878,'avoid'),
                                (429,891,'equipment'),(447,898,'avoid')],1):
        pts.append(point(i,u,v,reg,'M',c))
    return pd.DataFrame(pts)
# Centerlines of the visible long, lavender fragments. Do not bridge interruptions.
segments=[((277,821),(683,466)),((722,430),(770,388)),((785,374),(1084,112)),((1167,40),(1198,13))]
def lines():
    _,reg,_=fit(3)
    pts=[]
    for j,(a,b) in enumerate(segments):
        du,dv=np.subtract(b,a)
        m=math.hypot(du,dv)
        # Approx. 100 m step, sample matched offsets perpendicular to each segment.
        for k,t in enumerate(np.linspace(0,1,int(m*91/100)+1)):
            for off in [0,-100,100,-200,200,-400,400,-800,800,-1200,1200]:
                u=a[0]+t*du+off*dv/(m*91.)
                v=a[1]+t*dv-off*du/(m*91.)
                x,y=reg(u,v)
                pts.append(dict(segment=j+1,step=k,along_km=t*m*.091,offset_m=off,x=x,y=y,
                                from_center_nm=GEOD.inv(*center,x,y)[2]/1852.))
    return pd.DataFrame(pts)
def collect():
    pdf()
    pts=markers()
    print(pts.round(4).to_string(index=False))
    pts.to_csv(HOME/'review_markers.csv',index=False,float_format='%.7f')
    q=lines()
    print(q.groupby('segment').along_km.max())
    q.to_csv(HOME/'review_lines.csv',index=False,float_format='%.7f')
if __name__=='__main__':collect()
