"""Pilot only: coarse seeds can split a connected component. Use voids.py for the final inventory."""
from footprint import *
from geolocate import markers,GEOD,center
from proximity import enrich
from scipy.ndimage import distance_transform_edt
from scipy.spatial import cKDTree
import time
cv2.setNumThreads(1)
def biggest(mask):
    d=distance_transform_edt(np.pad(mask,1))[1:-1,1:-1]
    j,i=np.unravel_index(d.argmax(),d.shape)
    return i,j,float(d[j,i])
def components(x,y,z,connectivity=8):
    t=time.time()
    n,L,b,c=cv2.connectedComponentsWithStats(np.uint8(z==0),connectivity=connectivity,ltype=cv2.CV_32S)
    print('components',n,round(time.time()-t,1),flush=True)
    rows=[]
    for i in np.flatnonzero((b[:,4]>=4)&(b[:,2]>=2)&(b[:,3]>=2)):
        if i==0:continue
        l,top,w,h,size=b[i]
        if min(l,top)==0 or l+w>=len(x) or top+h>=len(y):continue
        mask=L[top:top+h,l:l+w]==i
        u,v,d=biggest(mask)
        xi,yi=x[l+u],y[top+v]
        area=cell_area(yi)*size
        rows.append(dict(component=int(i),x=xi,y=yi,cells=int(size),est_area=area,diam_cells=2*d,bx=w,by=h))
    df=pd.DataFrame(rows).sort_values('est_area',ascending=False)
    print('internal blanks >=4 cells',len(df),df.head(7).round(4).to_string(index=False),flush=True)
    return df
def site(r,x,y,R=1200,pixel=5):
    masks={k:window(a,x,y,R,pixel) for k,a in r.items()}
    allblank=np.maximum.reduce(list(masks.values()))==0
    size=allblank.shape[0];h=size//2
    if not allblank[h,h]:
        j,i=np.where(allblank[h-12:h+13,h-12:h+13]);d=(i-12)**2+(j-12)**2
        if len(d)==0 or d.min()>12**2:return {}
        j,i=j[d.argmin()]+h-12,i[d.argmin()]+h-12
    else:j=i=h
    n,L,b,c=cv2.connectedComponentsWithStats(np.uint8(allblank),connectivity=8)
    k=L[j,i]
    l,t,w,g,cnt=b[k]
    assert k!=0
    edge=min(l,t)==0 or max(l+w,t+g)==size
    if edge and R<2400:return site(r,x,y,R*2,pixel)
    mask=L==k
    u,v,d=biggest(mask[t:t+g,l:l+w])
    mx,my=scales(y)
    # Distance transform estimates the radius from cell center to nearest other center.
    xi=x+(l+u-h)*pixel/mx;yi=y+(h-t-v)*pixel/my
    cx=x+(c[k,0]-h)*pixel/mx;cy=y+(h-c[k,1])*pixel/my
    dist=distance_transform_edt(np.pad(mask[t:t+g,l:l+w],1))[1:-1,1:-1]*pixel
    contours,_=cv2.findContours(mask.astype('u1'),cv2.RETR_EXTERNAL,cv2.CHAIN_APPROX_SIMPLE)
    (rx,ry),(a,bb),angle=cv2.minAreaRect(np.concatenate(contours))
    ring=cv2.dilate(mask.astype('u1'),np.ones((41,41),'u1'))&~mask.astype('u1')
    flags={k:round(float(np.mean(v[ring>0])),6) if ring.any() else np.nan for k,v in masks.items()}
    return dict(x=xi,y=yi,cx=cx,cy=cy,km2=cnt*pixel**2*1.e-6,edge=int(edge),short_m=(min(a,bb)+1)*pixel,long_m=(max(a,bb)+1)*pixel,
                rad_m=d*pixel,**{f'core_{n}m_km2':float(np.sum(dist>=n)*pixel**2*1.e-6) for n in [50,100,150,200]},
                **flags)
def annotate(df):
    mx,my=scales(-33.4)
    pts=markers().query('kind=="pink"')
    tree=cKDTree(pts[['x','y']].values*np.array([mx,my]))
    d,i=tree.query(df[['cx','cy']].values*np.array([mx,my]))
    df['pink']=np.where(d<900,pts.id.to_numpy()[i],'')
    df['dist_pink_m']=np.where(d<900,d,np.nan)
    df['center_nm']=GEOD.inv(np.full(len(df),center[0]),np.full(len(df),center[1]),df.cx,df.cy)[2]/1852.
    enrich(df)
    df.sort_values(['edge','km2'],ascending=[True,False],inplace=True)
    df.insert(0,'hole',['G%04d'%(i+1) for i in range(len(df))])
    return df
def check(s):
    records=[];t=time.time()
    with rio.Env(GDAL_CACHEMAX=500000000),ExitStack() as stack:
        r=mask_sources(stack)
        assert len(r)==4
        for k,p in enumerate(s.itertuples()):
            z=site(r,p.x,p.y)
            if z:records.append(dict(component=p.component,x0=p.x,y0=p.y,est=p.est_area,**z))
            if k%250==0:print('refined',k,len(records),round(time.time()-t,1),flush=True)
    q=pd.DataFrame(records)
    # Coarse grid can split an irregular blank. Do not count two matches to the same large void twice.
    q['duplicate']=q.round({'cx':4,'cy':4}).duplicated(['cx','cy'],keep='first').astype('i4')
    return annotate(q)
def main():
    x,y,z=load()
    a=components(x,y,z)
    a.to_csv(CACHE/'coarse_blanks.csv',index=False,float_format='%.7f')
    b=check(a)
    b.to_csv(CACHE/'verified_blanks.csv',index=False,float_format='%.7f')
    for v in (b,b.query('center_nm<=40'),b.query('arc_40000_nm<5 and -36<=y<=-33')):
        v=v.query('edge==0 and duplicate==0')
        print(len(v),v.km2.sum(),v.core_100m_km2.sum(),sum(v.rad_m>=100),flush=True)
        print(v[['hole','x','y','km2','short_m','long_m','rad_m','pink','arc_40000_nm','OI18_km','ship25_area_km']].head(8).round(4).to_string(index=False))
if __name__=='__main__':main()
