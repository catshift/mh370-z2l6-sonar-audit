"""Same geometry for both instruments. No extrapolation into blank AUV tiles."""
from margins102 import *
sys.path.insert(0,str(ROOT))
import figstyle as fs
from matplotlib.colors import ListedColormap
def tile(f,s,c):
    x,y=inv(*plane(s[None,:],c[:,None]+centre(s,'plan')[None,:]))
    a=f.transform
    i=np.floor((x-a.c)/a.a).astype('i');j=np.floor((y-a.f)/a.e).astype('i')
    u=i.min();v=j.min()
    z=ga.readij(f,np.arange(u,i.max()+1),np.arange(v,j.max()+1))
    return z[j-v,i-u]
def run():
    f=fs.start('101–102','Geoscience Australia   /   5 m 拼图','同一条计划线的白块，有两组能在 AUV 图上复查',
        '两列分别显示 Go Phoenix 和 AUV 的灰度，橙线圈出同一组 243 恒值核心。每行左右同位置、同尺度，黑底表示发布图中没有数值。',11)
    for l,title in [(.066,'Go Phoenix    /    合成孔径声呐'),(.519,'AUV    /    侧扫声呐')]:
        fs.note(f,l,.743,title,13,fs.ink,True)
    p=groups()
    with ga.ExitStack() as st:
        f1,f2=ga.opens(st,['Go','AUV']).values()
        for k,(name,mid,hx,hy,caption,summary) in enumerate([
          ('S6',45.5,2.,.975,'第 6 段    /    s = 43.5–47.5 km','候选组距最近 AUV 有值中心约 5.13 km'),
          ('A53',53.15,2.,.975,'对照 A53    /    s = 51.15–55.15 km','3,308 个中心在 AUV 图内，最小余量 263 m'),
          ('A130',131.35,3.5,1.706,'对照 A130    /    s = 127.85–134.85 km','47,196 个中心在 AUV 图内，最小余量 974 m')]):
            v=.517-.216*k
            fs.note(f,.066,v+.187,caption,10.5,fs.muted,True);fs.note(f,.519,v+.187,summary,10.5,fs.teal,True)
            s=mid+np.arange(-int(hx*200),int(hx*200))*.005+.0025
            c=np.arange(-round(hy*200),round(hy*200))*.005+.0025
            q=p[p.label==name]
            mask=np.zeros((len(c),len(s)),'u1')
            i=np.rint((q.s-s[0])*200).astype(int);j=np.rint((q.z6*.001-c[0])*200).astype(int)
            assert min(i.min(),j.min())>=0 and i.max()<len(s) and j.max()<len(c)
            mask[j,i]=1
            mask=cv2.morphologyEx(mask,cv2.MORPH_CLOSE,np.ones((3,3),'u1'))
            levels=tuple([mid-hx,mid+hx,hy,-hy])
            for begin,r in [(.066,f1),(.519,f2)]:
                ax=f.add_axes([begin,v,.411,.162])
                z=tile(r,s,c)
                ax.imshow(z,cmap='gray',vmin=0,vmax=255,interpolation='nearest',extent=levels,aspect='auto')
                if r==f2 and name=='S6':assert not z.any()
                ax.contour(s,c,mask,levels=[.5],colors=['#ff8c47'],linewidths=.95)
                if r==f2 and name=='S6':fs.label(ax,mid,0,'此窗无 AUV 图值',10,'#e0edf3',True,ha='center',va='center')
                ax.set(xlim=levels[:2],ylim=levels[2:]);ax.axis('off')
                x=mid-hx+.16*hx
                ax.plot([x,x+.5],[.75*hy]*2,c='white',lw=2)
                fs.label(ax,x,.63*hy,'500 m',8,'white',True,bbox=dict(fc='#202b32a0',ec='none',pad=1.4))
    fs.note(f,.066,.049,'横向为沿弧里程，向右为东北。纵向相对计划线展开。不同产品的灰度方向与动态范围不能直接相比。',10,fs.muted)
    fs.note(f,.93,.049,'GA 2018    /    CC BY 4.0',9,fs.muted,False,ha='right')
    fs.save(f,P102/'auvs')
if __name__=='__main__':run()
