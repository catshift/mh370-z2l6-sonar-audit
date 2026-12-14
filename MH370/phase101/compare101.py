"""Vectorize the connected zero / low-detail object and verify every raster centre."""
from join101 import *
import json,shapely as sh
from affine import Affine
from rasterio.features import rasterize,shapes
sys.path.insert(0,str(ROOT))
import figstyle as fs
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle
def run():
    m=pd.read_csv(ROOT/'phase85'/'lookup.csv').iloc[1]
    with ga.ExitStack() as st:
        x,y,v,ok,area,dx,dy=window101(ga.opens(st),m)
    a=pd.read_csv(P101/'largest.csv')
    d=a.query("block==2 and conn==8 and (code=='zero' or (code=='union' and opening==9))")
    assert len(d)==2
    mask0=(v==0)&ok
    flat=cv2.morphologyEx((v==243).astype('u1'),cv2.MORPH_OPEN,np.ones((9,9),'u1')).astype(bool)&ok
    def pick(mask,r):
        j,i=np.argmin(abs(y-r.y)),np.argmin(abs(x-r.x))
        q,_,_=islands(mask,8)
        assert q[j,i]>0
        b=q==q[j,i]
        assert b.sum()==r.n
        return b,j,i
    z,j,i=pick(mask0,d[d.code=='zero'].iloc[0])
    g,j2,i2=pick(mask0|flat,d[d.code=='union'].iloc[0])
    assert j==j2 and i==i2 and np.all(z<=g)
    t=Affine(x[1]-x[0],0,x[0]-.5*(x[1]-x[0]),0,y[1]-y[0],y[0]-.5*(y[1]-y[0]))
    features=[]
    colors=['#156c78','#5db8b3','#de8b3d']
    masks=[z,g&mask0&~z,g&flat]
    for key,color,b in zip(['B0006','joined_0','opened_243'],colors,masks):
        rings=[sh.make_valid(sh.geometry.shape(h)) for h,c in shapes(b.astype('u1'),mask=b,connectivity=4,transform=t) if c]
        poly=sh.union_all(rings)
        assert poly.is_valid
        parts=[r for r in sh.get_parts(poly) if r.geom_type=='Polygon']
        poly=sh.union_all(parts)
        assert np.array_equal(rasterize([poly],out_shape=b.shape,transform=t),b)
        ar=(area*b.sum(1)).sum()
        print(key,b.sum(),ar)
        features.append(dict(type='Feature',properties=dict(part=key,n=int(b.sum()),km2=ar,fill=color),geometry=sh.geometry.mapping(poly)))
    obj=dict(type='FeatureCollection',features=features)
    (P101/'b0006.geojson').write_text(json.dumps(obj,separators=(',',':'))+'\n')
    again=json.loads((P101/'b0006.geojson').read_text())
    for f,b in zip(again['features'],masks):
        assert np.array_equal(rasterize([f['geometry']],out_shape=b.shape,transform=t),b)
    fig=fs.start('101','Go Phoenix   /   Z2L6   /   第 2 段','B0006 连上了旁边的恒值块，最宽处仍在原地',
        '原图中数值为 0 的最大连片约 1.49 km²。纳入相邻的 243 低纹理区后，连片增至 2.19 km²，最大内接圆半径仍为 361 m。',9)
    rr,cc=np.where(g);w=max(np.ptp(rr)*dy,np.ptp(cc)*dx)*.55
    cx=(cc.min()+cc.max()-2*i)*dx/2;cy=(2*j-rr.min()-rr.max())*dy/2
    box=[(-i-.5)*dx,(len(x)-i-.5)*dx,(j-len(y)+.5)*dy,(j+.5)*dy]
    for k,title in enumerate(['发布图灰度    /    黑色为 0','连片分解    /    白圈为最大内接圆']):
        ax=fig.add_axes([.054+k*.459,.19,.432,.53])
        fs.note(fig,.075+k*.459,.755,title,12,fs.ink,True)
        if k:
            color=np.full((*v.shape,3),.91,dtype='f')
            color+=.064*(v.astype('f')[:,:,None]/255.)
            for c,b in zip(colors,masks):color[b]=to_rgb(c)
            ax.imshow(color,extent=box,interpolation='nearest')
            ax.add_patch(Circle((0,0),361.160505,facecolor='none',edgecolor='white',lw=1.9))
            ax.plot(0.,0.,'o',color='white',ms=4)
        else:
            ax.imshow(np.clip(v,0,255),extent=box,cmap='gray',vmin=0,vmax=255,interpolation='nearest')
            ax.plot(0.,0.,'+',color='white',ms=8,mew=1.7)
        ww=1.25*w
        ax.set_xlim(cx-ww,cx+ww);ax.set_ylim(cy-w,cy+w);ax.axis('off')
        a0=cx-.91*ww;b0=cy-.88*w
        c0=fs.ink if k else 'white'
        ax.plot([a0,a0+500],[b0,b0],lw=2.7,color=c0)
        fs.label(ax,a0,b0+.04*w,'500 m',10,c0,True,va='bottom')
    for p,c,title in zip([.089,.37,.646],colors,['原连片   1.488 km²','新连入的 0 值   0.177 km²','新增的 243 区   0.525 km²']):
        fs.note(fig,p,.132,'■',19,c,True);fs.note(fig,p+.025,.132,title,11,fs.ink,True)
    fs.note(fig,.086,.064,'北朝上。两图同范围。8 邻接，243 经 9 × 9 开运算。图形相接不说明水下实际失效。',10,fs.muted)
    fs.note(fig,.922,.064,'GA 2018    /    CC BY 4.0',10,fs.muted,ha='right')
    fs.save(fig,P101/'b0006')
if __name__=='__main__':run()
