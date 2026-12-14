"""Scientific plots of the original GA crops with explicit coverage overlays."""
from layers import *
from figstyle import *
from matplotlib.colors import ListedColormap
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
def chip(ax,r,x,y,R=1510,measure=500):
    z=window(r,x,y,R)
    key=Path(r.name).stem
    data,valid=strength(z,key)
    lo,hi=np.percentile(data[valid],[.8,99.2])
    norm=np.clip((data-lo)/max(1,hi-lo),0,1)
    # Normalize to the visible area of each image for legibility. Not a dB scale.
    mat=np.stack([norm*.83+.08,norm*.81+.1,norm*.78+.14],axis=2)
    mat[~valid]=[1.,.814,.533]
    ax.imshow(mat,extent=(-R-2.5,R+2.5,-R-2.5,R+2.5),interpolation='nearest')
    ax.set(xlim=(-R,R),ylim=(-R,R));ax.axis('off')
    if measure:
        yy=-R*.84
        ax.plot([-R*.88,-R*.88+measure],[yy,yy],color=ink,lw=5,solid_capstyle='butt')
        ax.plot([-R*.88,-R*.88+measure],[yy,yy],color='white',lw=2.2,solid_capstyle='butt')
        label(ax,-R*.84+measure,yy,f'{measure} m',9,'white',True,va='center',bbox=dict(facecolor=ink,edgecolor='none',alpha=.8,pad=1.6))
    return z
def gap_panels():
    f=start('06   /   旧声呐覆盖','Go Phoenix   ·   2014–2015   ·   北向上','三处值得调阅原始测线的海区',
            '橙色是这幅展示图中的零值，白圈位于四图合并后仍为空白的区域内。每幅宽约 3 公里，亮度分别拉伸，不能跨图比较强度。',8.6)
    q=selected().set_index('id')
    groups=[(['B0006'],'较大空白','附近 1 km 内海底高差约 308 m'),
            (['B0014','B0011'],'相邻双缺口','两侧边界平直，中间保留一条测线'),
            (['B0047','B0049'],'已标记的故障区','与 2022 年复查图上的粉色区域重合')]
    with rio.open(tif('Go')) as r:
        for k,(ids,title,subtitle) in enumerate(groups):
            data=q.loc[ids]
            x,y=data.cx.mean(),data.cy.mean()
            off=.054+k*.305
            note(f,off,.717,title,14,ink,True)
            ax=f.add_axes([off,.239,.279,.454])
            chip(ax,r,x,y,1500)
            mx,my=scales(y)
            for p in data.itertuples():
                xx=(p.x-x)*mx;yy=(p.y-y)*my
                ax.add_patch(Circle((xx,yy),min(p.min_radius_m,p.native_clear_m),fill=False,color=ink,lw=3))
                ax.add_patch(Circle((xx,yy),min(p.min_radius_m,p.native_clear_m),fill=False,color='white',lw=1.4))
                s=1 if xx>0 and len(data)>1 else -1
                ax.plot([xx+s*p.min_radius_m,xx+s*(p.min_radius_m+140)],[yy,yy],color='white',lw=1.5)
                label(ax,xx+s*(p.min_radius_m+145),yy,p.Index,9,'white',True,ha='left' if s>0 else 'right',va='center',
                      bbox=dict(facecolor=ink,alpha=.9,edgecolor='none',pad=2.5))
            note(f,off,.197,f'{-y:.3f}°S   {x:.3f}°E     /     {data.km2.sum():.3f} km²',11,teal,True)
            note(f,off,.153,subtitle,10,muted)
    note(f,.054,.088,'坐标为各图中心，面积为图中标注空白的合计。未获得原始全分辨率数据或后续调查的完整航迹，不能凭空白推断飞机位置。',10,muted)
    note(f,.054,.051,'Source: Governments of Australia, Malaysia and the People’s Republic of China, 2018. Geoscience Australia Phase 2. CC BY 4.0.  裁切及标注',9,muted)
    save(f,HOME/'gaps')
def check_wrecks():
    s=controls()
    fig=start('06   /   已知目标','GA 声呐拼图   ·   西澳博物馆报告 322','两艘已知沉船在附近很显眼，全区排序却不同',
              '以官方标记为中心看 75 m 内的最强回波。另用博物馆坐标重做计算，两个位置相差约 44 m 和 38 m。',10.5)
    q=pd.read_csv(HOME/'response.csv')
    with ExitStack() as st:
        raw=opens(st,['AUV','Tow'])
        for j,(sensor,name) in enumerate([('AUV','自主式潜水器'),('Tow','深拖侧扫')]):
            note(fig,.057+.226*j,.732,name,12,ink,True)
        for k,tag in enumerate(['IOS-001','IOS-002']):
            p=s[(s.ref==tag)&(s.origin!='museum')].iloc[0]
            b=s[s.name==tag].iloc[0]
            dx,dy=scales(p.y)
            off=.421-k*.304
            for j,r in enumerate(raw.values()):
                ax=fig.add_axes([.055+.226*j,off,.207,.275])
                chip(ax,r,p.x,p.y,265,100)
                ax.add_patch(Circle((0,0),75,edgecolor='#7cecd7',lw=1.5,fill=False))
                ax.plot(0,0,'+',mew=1.6,color='#7cecd7',ms=11)
                ax.plot((b.x-p.x)*dx,(b.y-p.y)*dy,'x',mew=1.7,color='#ffbc45',ms=9)
            m=q[(q.name==p['name'])&(q.radius_m==75)&(q.metric=='pair40')].iloc[0]
            note(fig,.533,off+.236,tag,16,ink,True)
            note(fig,.533,off+.177,f'重复分数 {m.score:.2f}    /    附近 {int(m.nref)} 个对照均更低',12,teal,True)
            note(fig,.533,off+.125,f'周围对照最高 {m.max_ref:.2f}    ·    全幅筛选门槛 2.50',11,muted)
            note(fig,.533,off+.064,['这艘沉船会漏掉。','这艘沉船超过门槛。'][k],12,rust,True)
    note(fig,.055,.078,'青色十字为 GA 位置，黄色叉为博物馆位置。圆圈半径 75 m。各图单独拉伸亮度，每幅宽约 530 m。两例不足以测算一般检出率。',10,muted)
    note(fig,.055,.044,'Source: Governments of Australia, Malaysia and the People’s Republic of China, 2018. Geoscience Australia Phase 2. CC BY 4.0.  裁切及标注',9,muted)
    save(fig,HOME/'controls')
if __name__=='__main__':gap_panels();check_wrecks()
