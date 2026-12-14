"""Cartographic comparison from computed masks, with no raw photograph or vessel track."""
from bounds import *
sys.path.insert(0,str(HERE.parent))
import figstyle as fs
from matplotlib.colors import ListedColormap
from matplotlib import patches
from matplotlib.lines import Line2D
def fig():
    green,ok=principal();d=common()
    s=pd.read_csv(HERE/'test.csv').set_index('id')
    x,y=m.X,m.Y
    old=d['n']>=3; zone=(abs(d['arc'])<=74.08)&~current()&~old
    w=s.loc['C1']
    inside=(y>=w.s-1e-6)&(y<=w.n+1e-6)&(x>=w.w-1e-6)&(x<=w.e+1e-6)
    possible=zone&~d['caption']&inside
    f=fs.start('35','海底覆盖  /  2018 年马来西亚周报','同一片海，2018 年的两种画法改变了 C1 的空白面积',
        '固定第七弧、澳方展示图和船位假设，只换 2018 年边界。橙色表示原模型允许为空、周报已经着色的格子。',h=8.8)
    ax=fs.axes(f,[.077,.222,.477,.503],None)
    u=(x>=91.60)&(x<=93.53)&(y>=-36.38)&(y<=-35.08)
    grid=np.zeros_like(y,dtype='uint8');grid[old]=1;grid[green&ok]=2
    grid[possible&green&ok]=3;grid[possible&~green]=4
    ax.pcolormesh(m.x,m.y,grid,cmap=ListedColormap(['#ebf0f0','#c1d1d8','#68b5a4','#d67536','#773839']),vmin=0,vmax=4,shading='nearest',rasterized=True)
    ax.contour(x,y,d['caption'].astype(float),levels=[.5],colors=fs.ink,linestyles='dashed',linewidths=1.5)
    ax.add_patch(patches.Rectangle((w.w-.005,w.s-.005),w.e-w.w+.01,w.n-w.s+.01,fill=False,ec=fs.ink,lw=1.6))
    ax.plot(w.lon,w.lat,'o',mec=fs.ink,mfc='white',mew=1.9,ms=8,zorder=5)
    fs.label(ax,w.lon+.045,w.lat+.092,'C1 重心',11,fs.ink,True,bbox=dict(boxstyle='round,pad=.25',facecolor='white',edgecolor='none',alpha=.95))
    ax.set_xlim(91.56,93.6);ax.set_ylim(-36.37,-35.08);ax.set_aspect(1/np.cos(np.radians(35.7)))
    ax.set_xticks([91.8,92.3,92.8,93.3],['91.8°E','92.3°E','92.8°E','93.3°E'])
    ax.set_yticks([-36.2,-35.9,-35.6,-35.3],['36.2°S','35.9°S','35.6°S','35.3°S'])
    ax.plot([91.68,91.901],[-36.28]*2,color=fs.ink,lw=3)
    fs.label(ax,91.79,-36.25,'20 km',10,fs.ink,True,ha='center')
    fs.note(f,.074,.753,'左图框线标出 C1 的经纬范围',13,fs.ink,True)
    leg=[patches.Patch(fc='#c1d1d8',label='澳方早期图'),patches.Patch(fc='#68b5a4',label='周报着色'),
        patches.Patch(fc='#773839',label='两图都空'),Line2D([0],[0],ls='--',color=fs.ink,label='折线闭合边界')]
    ax.legend(handles=leg,loc='upper center',bbox_to_anchor=(.5,-.105),ncol=4,frameon=False,
              prop=fs.font(9.2),handlelength=1.25,handletextpad=.55,columnspacing=1.)
    fs.note(f,.598,.753,'整框可留作空白的格数',13,fs.ink,True)
    aa=fs.axes(f,[.598,.384,.337,.31],None)
    for k in aa.spines.values():k.set_visible(False)
    rows=[('按原研究闭合折线',1543,fs.muted),('按第 18 期着色',191,fs.teal),('按周报描图',198,fs.teal)]
    for i,(label,v,c) in enumerate(rows):
        z=3-i
        aa.barh(z,1600,color='#e2eaeb',height=.34)
        aa.barh(z,v,color=c,height=.34)
        fs.label(aa,0,z+.29,label,11,fs.ink,False,va='bottom')
        fs.label(aa,1590,z+.29,format(v,','),12,c,True,ha='right',va='bottom')
    aa.vlines(1451,.60,3.15,colors=fs.rust,lw=1.4,linestyles=':')
    fs.label(aa,1588,.27,'原比例至少需要 1,451 格',11,fs.rust,True,ha='right')
    aa.set_xlim(0,1600);aa.set_ylim(0,3.85);aa.set_xticks([]);aa.set_yticks([])
    fs.note(f,.599,.307,'整图平移检验',12,fs.ink,True)
    fs.note(f,.599,.251,'三期周报、九种读图方式、八个方向平移 5 km，',10.6,fs.muted)
    fs.note(f,.599,.207,'最多留下 691 格。不同设置共用地图。',10.6,fs.muted)
    fs.note(f,.055,.082,'C1 是 Pinho 模型 C 的首位连通区。每格 0.01° × 0.01°。只比较图上状态，不能确认声呐质量或排除飞机。',10.3,fs.ink)
    fs.note(f,.055,.045,'资料    Pinho 2026   /   MH370-CAPTION   /   MOT Malaysia 2018   /   Lilani   /   Geoscience Australia     ·     第 35 轮独立配准计算',9.4,fs.muted)
    fs.save(f,HERE/'box')
if __name__=='__main__':fig()
