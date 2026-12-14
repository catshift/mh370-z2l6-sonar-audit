"""Visual evidence of the mosaic switch and consequences of using nominal line spacing."""
from edge100 import *
sys.path.insert(0,str(ROOT))
from figstyle import *
def run():
    f=start('98–100','Go Phoenix   /   Z2L6   /   5 m 发布图','白块外缘的变化，也出现在普通影像里',
            '在 87 段远离双侧恒值区的图像中，75 段两侧最强的候选接缝都符合预期。拼图边界会影响白块大小。',10.2)
    ax=axes(f,[.104,.555,.821,.175])
    a=pd.read_csv(P99/'parts.csv').query('keep')
    ax.axhline(0,color=ink,lw=.9)
    ax.axvline(35,color=muted,lw=.9,ls='--')
    for col,axis,shape in [(teal,'NW','o'),(rust,'SE','^')]:
        ax.scatter(a.s,a[axis],s=20,c=col,marker=shape,alpha=.84,zorder=4)
    ax.set(xlim=(-10,55),ylim=(-110,106),xticks=np.arange(-10,56,5),yticks=[-80,-40,0,40,80])
    note(f,.072,.758,'接缝强度差     1,000 m 峰值 减 600 m 峰值',12,ink,True)
    note(f,.715,.758,'●  西北侧',11,teal,True);note(f,.814,.758,'▲  东南侧',11,rust,True)
    label(ax,8,81,'偏向 1,000 m',10,muted,True)
    label(ax,9,-78,'偏向 600 m',10,muted,True)
    label(ax,35.65,81,'预设分界  35 km',10,muted)
    note(f,.104,.496,'沿弧里程 s（km）     西南 → 东北，零点在 B0006 附近。空档为排除段。',10,muted)
    note(f,.075,.431,'交叠带的沿线突变',13,ink,True)
    note(f,.514,.431,'只取距中线 600 m 内的恒值核心',13,ink,True)
    s,c=lattice();q=(s>=35.3)&(s<36.7)
    a,b=slices(s[q],image79()[:,q],c)
    for j,(tag,arr,mid,col) in enumerate([('西北',a,35.9225,teal),('东南',b,36.0575,rust)]):
        ax=f.add_axes([.119,.265-.151*j,.328,.123])
        ax.imshow(arr[:,70:230].T,cmap='gray',origin='lower',aspect='auto',interpolation='nearest',
                   vmin=0,vmax=177,extent=(35.3,36.7,350,1150))
        ax.tick_params(length=0,pad=6,labelcolor=muted,labelsize=10)
        ax.set_yticks([600,1000])
        ax.set_xticks([] if not j else [35.4,35.7,36,36.3,36.6])
        note(f,.065,.328-.151*j,tag,10,col,True)
        for z in (600,1000):ax.axhline(z,c=col,ls='--',lw=1,alpha=.85)
        ax.plot([mid,mid],[650,950],color=col,lw=2.2)
        for sp in ax.spines.values():sp.set_visible(False)
        label(ax,mid+.03,807,'%.2f km'%mid,10,'white',True,va='center',bbox=dict(fc=col,ec='none',pad=3))
    ax=axes(f,[.569,.117,.318,.253],grid=None)
    blocks=pd.read_csv(P98/'blocks.csv').query('mode=="axis"')
    p=blocks[blocks.limit==10000];q=blocks[blocks.limit==600]
    h=np.arange(6)
    ax.barh(h,p.area,color='#cddce1',height=.60)
    ax.barh(h,q.area,color=[teal]*5+[blue],height=.60)
    ax.set_yticks(h,['0'+str(i) for i in range(1,7)])
    ax.set(ylim=(5.6,-.6),xlim=(0,.81),xticks=np.arange(0,.81,.2))
    for i,(x,y) in enumerate(zip(q.area,p.area)):
        label(ax,y+.016,i,'%.3f'%x,10,ink,True,va='center')
    note(f,.57,.394,'灰底为完整核心，数值为带内面积（km²）',10,muted)
    note(f,.074,.045,'图像经展开及对比度拉伸，纵轴为距中线米数。仅比较公开拼图，不据此判断原始声呐的有效范围。',10,muted)
    note(f,.93,.045,'GA 2018    /    CC BY 4.0',9,muted,False,ha='right')
    save(f,P100/'edge')
if __name__=='__main__':run()
