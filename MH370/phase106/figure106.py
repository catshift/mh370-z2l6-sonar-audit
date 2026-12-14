"""Show the support problem in the published grid coordinates, before changing any POD law."""
from coverage106 import *
sys.path.insert(0,str(R103))
import figstyle as fs
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle
def run():
    m=dict(np.load(C106/'full25.npz'))
    missing=~raw['has_bathy']
    z=m['mosaic']
    f=fs.start('106','GA 原生图    /    47,300 个细格','模型把一部分已有图像的海底当成了零检测率',
        '沿第七弧展开。橙色表示原模型没有水深样本、给了零检测率，却能在澳方图中找到影像。原前十格位于别处。',9.4)
    ax=fs.axes(f,[.08,.43,.84,.31],None)
    rgb=np.ones((*shape,3))
    rgb[~missing]=to_rgb('#e0eaf0')
    paint=np.full((*shape,3),to_rgb(fs.teal))
    paint[missing&(pod==0)]=to_rgb(fs.rust)
    paint[missing&(pod>0)]=to_rgb(fs.amber)
    rgb+=z[:,:,None]*(paint-rgb)
    ax.imshow(rgb.transpose(1,0,2),origin='lower',interpolation='nearest',extent=[se[0],se[-1],de[0],de[-1]],aspect='auto')
    ax.axhline(0.,lw=1.,ls='--',c=fs.ink)
    for d in [-40,40]:ax.axhline(d,c=fs.muted,lw=.7,ls=':',zorder=2)
    for r in targets.itertuples():
        ax.add_patch(Rectangle((r.s_along_nm-5,r.d_cross_nm-5),10,10,edgecolor=fs.ink,facecolor='#bdcbd8',lw=.9))
    fs.label(ax,253,94,'原前十格',10,fs.ink,True)
    fs.label(ax,432,5,'第七弧',10,fs.ink)
    fs.label(ax,-345,113,'横距    /    海里',10,fs.muted)
    fs.label(ax,480,-69,'沿弧向北    /    海里  →',10,fs.muted,ha='right')
    ax.set(xlim=(-360,500),ylim=(-80,140),yticks=[-80,-40,0,40,80,120])
    for x,k,title in [(.081,'#d6e3ec','七块水深图覆盖'),(.30,fs.teal,'澳方图与水深图重叠'),(.51,fs.rust,'漏计，原检测率为零'),(.745,fs.amber,'漏计，原检测率非零')]:
        fs.note(f,x,.355,'■',16,k,True);fs.note(f,x+.024,.355,title,10,fs.ink)
    a=pd.read_csv(P106/'by_latitude.csv').query("name=='zero'")
    for x,val,sub in [(.079,f'{a.visible.sum():,.0f} km²','橙色部分，按可见比例累加'),(.385,f'{a.inner25.sum():,.0f} km²','其中格心在弧两侧 25 海里以内'),(.69,'1,092 / 1,092','可见过半的格在直接抽查时也过半')]:
        fs.note(f,x,.245,val,19,fs.rust,True)
        fs.note(f,x,.177,sub,10,fs.ink)
    fs.note(f,.079,.077,'按公开图的非空像元计。未查验逐条声呐质量，不能由此扣除已搜面积。',10,fs.muted)
    fs.note(f,.918,.077,'GA 2018    /    Pinho 2026    /    CC BY 4.0',9,fs.muted,ha='right')
    fs.save(f,P106/'gaps')
if __name__=='__main__':run()
