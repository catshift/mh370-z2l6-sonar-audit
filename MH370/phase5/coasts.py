"""Rasterized first land contact, from Wessel & Smith GSHHG v2.3.7 raw global coastline polygons."""
from pathlib import Path
from hashlib import sha256
import sys,zipfile,struct
import numpy as np
from rasterio.features import rasterize
from affine import Affine
from shapely.geometry import Polygon
import pandas as pd
import cv2
HOME=Path(__file__).resolve().parent
CACHE=HOME/'.cache'
CACHE.mkdir(exist_ok=True)
sys.path.insert(0,str(HOME.parent))
from get_archive import archive
URL='https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-bin-2.3.7.zip'
DIGEST='28600e8f7a08645aab43079326df6504212ec5ccb2b4bcf3b5f4f12ed60e82bc'
source=CACHE/'gshhg-bin-2.3.7.zip'
# lower left and upper right, degrees. Raster row zero is in the south.
W,S,E,N=28,-51,121,-2
IDs={1:1,6:2,10:3,183:4,218:5,320:6,1406:7,1059:8,243:9,560:10}
classes={1:'Africa mainland',2:'Australia mainland',3:'Madagascar mainland',4:'Reunion',5:'Mauritius',
         6:'Pemba',7:'Rodrigues',8:'Nosy Boraha',9:'Zanzibar',10:'Mafia',11:'Other islands/land'}
def read():
    if not source.exists():archive(URL,source,2097152,3)
    assert sha256(source.read_bytes()).hexdigest()==DIGEST
    data=zipfile.ZipFile(source).read('gshhs_f.b')
    o=0
    while o<len(data):
        i,n,f,w,e,s,t,area,full,container,anc=struct.unpack_from('>11i',data,o)
        o+=44+8*n
        if (f&255)!=1 or w>E*1e6 or e<W*1e6 or t<S*1e6 or s>N*1e6:continue
        a=np.frombuffer(data,'>i4',offset=o-n*8,count=n*2).reshape(-1,2)*1e-6
        if w<0:a[a[:,0]>270,0]-=360
        assert (np.abs(np.array((w,e,s,t))*1e-6-np.r_[a[:,0].min(),a[:,0].max(),a[:,1].min(),a[:,1].max()])<.0001).all()
        if n>=3:yield i,a
    assert o==len(data)
def raster(k=100,margin=0):
    assert k in (50,100,200)
    pairs=list(read())
    a=rasterize(((Polygon(p),IDs.get(i,11)) for i,p in pairs),out_shape=((N-S)*k,(E-W)*k),
                transform=Affine(1/k,0,W,0,1/k,S),dtype='uint8')
    # Optional buffer in *raster cells*, used only in sensitivity runs.
    if margin:
        pad=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(margin*2+1,margin*2+1))
        m=cv2.dilate(a,pad)
        a[a==0]=m[a==0]
    rows=[]
    for i,p in pairs:
        if i not in IDs:continue
        x,y=p.mean(axis=0)
        l,u=p.min(axis=0);r,v=p.max(axis=0)
        ll=max(0,int((l-W)*k));rr=min(int((r-W)*k)+2,a.shape[1])
        bb=max(0,int((u-S)*k));tt=min(int((v-S)*k)+2,a.shape[0])
        c=IDs[i]
        ix,iy=np.where(a[bb:tt,ll:rr]==c)
        assert len(ix)>0
        rows.append(dict(resolution=k,margin=margin,polygon=i,name=classes[c],code=c,n=len(p),west=l,east=r,south=u,north=v,
                         raster_area_km2=(111.195/k)**2*np.cos(np.deg2rad(S+(ix+bb+.5)/k)).sum()))
    # Twelve checks covering open water and land in each of the three confirmed recovery areas.
    tests=[(55.5,-21.1,4),(57.55,-20.2,5),(39.73,-5.21,6),(63.42,-19.71,7),(46,-20,3),(115.95,-31.95,2),
           (54.6,-21,0),(55.9,-20.6,0),(57.9,-19.75,0),(39.37,-5.06,0),(39.98,-5.2,0),(93,-35,0)]
    for x,y,c in tests:
        q=a[int((y-S)*k),int((x-W)*k)]
        assert q==c,(x,y,c,q)
    # Quick coastal flag per 0.1 degree, extended 0.2 degrees around each occupied block.
    b=k//10
    coarse=a.reshape(a.shape[0]//b,b,a.shape[1]//b,b).max(axis=(1,3))
    near=cv2.dilate(coarse,np.ones((5,5),'u1'))
    np.savez_compressed(CACHE/f'coast-{k}-{margin}.npz',coast=a,near=near,base=[W,S,k])
    print(k,margin,len(pairs),len(rows),flush=True)
    return rows
def run():
    rows=[]
    for k,b in [(100,0),(50,0),(200,0),(100,3)]:rows+=raster(k,b)
    f=pd.DataFrame(rows)
    f.to_csv(HOME/'coast_check.csv',index=False,float_format='%.5f')
    print(f.query('code>=4 and margin==0').pivot(index='name',columns='resolution',values='raster_area_km2').round(1))
if __name__=='__main__':run()
