"""Three reproducible figures, using only derived observations and simulation results."""
from aggregate import *
from figstyle import *
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon,Rectangle
from matplotlib.colors import LinearSegmentedColormap,PowerNorm
from matplotlib.ticker import FuncFormatter
from geostrophy import GP,data
from scipy.interpolate import RegularGridInterpolator as RGI
def rule(f,z=.218):
    f.add_artist(Line2D([.055,.945],[z,z],color=fog,lw=1.5,transform=f.transFigure))
def location(ax,x,y,lab,p,q,c=ink):
    ax.scatter([x],[y],s=61,facecolor=bg,edgecolor=c,lw=1.9,zorder=6)
    ax.plot([x,p],[y,q],lw=2.1,color=bg,zorder=4.8)
    ax.plot([x,p],[y,q],lw=.9,color=c,zorder=5)
    label(ax,p,q,lab,10,c,True,ha=('left' if p>=x else 'right'),va='center',zorder=7,
          bbox=dict(facecolor=bg,edgecolor='none',alpha=.90,pad=2.1))
def marine(ax,limits=(89.87,93.95,-36.6,-33.75),show=True):
    w,e,s,n=limits
    ax.set(xlim=(w,e),ylim=(s,n),aspect=1/np.cos(np.deg2rad((s+n)/2)))
    ax.xaxis.set_major_locator(plt.MultipleLocator(1))
    ax.yaxis.set_major_locator(plt.MultipleLocator(1))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:.0f}°E'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{-x:.0f}°S'))
    lat=np.linspace(s,n,120)
    lon=np.array([pr.base.arc(y,20000) for y in lat])
    ax.plot(lon,lat,ls=(0,(5,3)),lw=1.7,color=rust,zorder=4)
    if not show:return
    for i,(p,obs) in components().items():
        ax.add_patch(Polygon(np.array(p.exterior.coords),facecolor='#ffffffaa',edgecolor=ink,lw=1.0,zorder=3))
        a=obs[obs.rating==5]
        ax.scatter(a.lon,a.lat,s=10,color=ink,zorder=5)
        label(ax,p.centroid.x,p.bounds[3]+.06 if i>2 else p.bounds[1]-.075,str(i),9,ink,True,ha='center',va='center',
             bbox=dict(facecolor=bg,edgecolor='none',alpha=.85,pad=1),zorder=6)
def choice():
    q=pd.read_csv(ROOT/'grid_stats.csv.gz')
    f=start('07   /   影像与海漂','3 月 8 日至 23 日    ·    10 km 间距    ·    4,158 个模拟起点',
            '只看东北图幅和同时考虑三幅图，起点相差约 175 公里',
            '每个网格点都是假设的出发位置。颜色越深，模拟物抵达指定图幅的比例或综合分数越高。两张图的色标范围不同。',h=9.85)
    v=pd.read_csv(ROOT/'replica_stats.csv').set_index('site')
    cmap=LinearSegmentedColormap.from_list('sea',['#f0f4f3','#c5e2e0','#77c5bc','#228e8e','#145872','#112e46'])
    def reshape(s):return np.array(s).reshape(63,66)
    for i,(col,head,ref,top,tick) in enumerate([('mean_northeast','01    东北图幅到达率','G1887',3.,[0,.5,1,2,3]),
            ('mean_geomean','02    三幅图到达率的几何平均','G2333',.75,[0,.125,.25,.5,.75])]):
        left=.095+i*.467
        ax=axes(f,[left,.354,.378,.387],None)
        note(f,left,.758,head,13,ink,True)
        z=reshape(q[col])*100
        im=ax.pcolormesh(reshape(q.lon),reshape(q.lat),z,cmap=cmap,shading='nearest',norm=PowerNorm(.58,vmin=0,vmax=top))
        marine(ax)
        p=v.loc[ref]
        location(ax,p.lon,p.lat,('G1887' if not i else 'G2333'),(93.10 if not i else 91.77),(-35.38 if not i else -34.84))
        if i:location(ax,v.loc['G2009'].lon,v.loc['G2009'].lat,'G2009',91.41,-35.95,blue)
        label(ax,93.72,-34.45,'第七弧',10,rust,True,rotation=43,ha='center',va='center')
        cb=f.colorbar(im,cax=f.add_axes([left,.292,.371,.013]),orientation='horizontal',ticks=tick)
        cb.outline.set_visible(False);cb.ax.tick_params(labelsize=9,length=0,pad=5,colors=muted)
        cb.ax.set_xticklabels([f'{j:g}%' for j in tick])
    rule(f,.224)
    note(f,.055,.180,'空心圆为代表点。黑框为 4 幅图的大致边界，黑点是 5 级标记。虚线采用 2 万英尺假设，未据此筛选底图。',11,ink,True)
    note(f,.055,.128,'八套海流分别模拟，三种风阻合并后按海流等权。左图只看第 4 幅，右图合并第 1、3、4 幅。两项都无法证明影像物体的身份。',10,muted)
    note(f,.055,.071,'来源    GA / CNES 公开标记表    ·    BRAN、IMOS、HYCOM    ·    CAWCR    ·    本地模拟    /    复算后，距弧 25 海里内的三图指标以 G2009 较高。',9,muted)
    save(f,ROOT/'origins')
def ne():
    q=pd.read_csv(ROOT/'replica.csv.gz')
    b=pd.read_csv(ROOT/'balanced.csv.gz')
    q=pd.concat([q,b[b.field=='all']])
    q=q[(q.site=='east1')&q.model.isin(MAIN)].groupby('field')[['f4','n','f4_r5_5']].sum()
    keys=['B15','B16','march','B23','DM','NRT','HY53','HY91','all']
    names=['BRAN 2015','BRAN 2016','BRAN 2020','BRAN 2023','IMOS 延迟','IMOS 近实时','HYCOM 53.X','HYCOM 91.0','逐轨测高重建']
    z=q.loc[keys]
    f=start('07   /   影像与海漂','东侧参考点     35.6°S    92.8°E',
            '同一个起点，抵达东北图幅的次数从 0 到 17,839',
            '每行共 30 万条模拟路线。改变海流资料，保持起点、波浪和风场、扩散强度以及三类物体的比重一致。',h=9.65)
    a=axes(f,[.189,.247,.354,.481],'x')
    y=np.arange(len(z))[::-1]
    c=[blue]*4+[teal]*2+[muted]*2+[rust]
    a.barh(y,z.f4,height=.43,color=c)
    a.set(yticks=[],xticks=[0,5000,10000,15000],xlim=(0,20750),ylim=(-.75,8.75))
    a.set_xticklabels(['0','5,000','10,000','15,000'])
    a.spines['left'].set_visible(False)
    for j,val,n,cl in zip(y,z.f4,names,c):
        label(a,-750,j,n,11,ink,True,ha='right',va='center',clip_on=False)
        label(a,val+400,j,f'{val:,}',10,cl,True,va='center')
    note(f,.055,.762,'01    漂入图内的次数',13,ink,True)
    note(f,.606,.762,'02    进入图后，落在标记 5 km 内的比例',13,ink,True)
    b=axes(f,[.636,.247,.266,.481],'x')
    half=pd.read_csv(ROOT/'scene_areas.csv').query('scene==4').fraction5.item()
    b.axvline(100*half,c=rust,ls=(0,(4,4)),lw=1.55)
    for j,v,near,cl in zip(y,z.f4,z.f4_r5_5,c):
        if v<300:
            label(b,43.5,j,'样本不足 300 次',10,muted,va='center')
            continue
        r=near/v*100
        b.scatter(r,j,c=cl,s=56,edgecolor='white',zorder=4)
        right=r>=half*100
        label(b,r+(.54 if right else -.54),j,f'{r:.1f}%',10,ink,True,va='center',ha='left' if right else 'right')
    b.set(yticks=[],ylim=a.get_ylim(),xlim=(42,60.6),xticks=[43,47,51,55,59])
    b.set_xticklabels(['43%','47%','51%','55%','59%'])
    b.spines['left'].set_visible(False)
    rule(f,.182)
    note(f,.055,.134,'虚线 50.2% 是这些圆在第 4 幅图中所占的面积比例。进入圆内的模拟物占比与这个均匀分布参照值接近。',11,ink,True)
    note(f,.055,.079,'单个资料中的零次仅表示有限样本未到达。九种流场共享部分观测。重建流场仅含地转流，结果见文中方法和观测误差检验。',10,muted)
    save(f,ROOT/'northeast')
def currents():
    f=start('07   /   逐轨测高','海面高度与地转流     ·     2014 年 3 月',
            '东侧参考点的水流向西，南北分量对模型更敏感',
            '按 144 条测高轨道重建海面高度，叠加平均海面地形后求地转速度。右图在同一位置逐日取值，阴影只含插值模型的不确定性。',h=9.65)
    display=ROOT/'current_display.npz'
    if (GP/'all.npz').exists():
        t,y,x,vel=data('all')
        with np.load(GP/'all.npz') as z:sla=z['sla']
        i=int(np.where(t==8.)[0][0])
        np.savez_compressed(display,x=x,y=y,sla=sla[i],vel=vel[i])
    with np.load(display) as z:x,y,sla,vel=[z[k] for k in ('x','y','sla','vel')]
    note(f,.067,.755,'01    3 月 16 日海面高度异常与地转流',13,ink,True)
    a=axes(f,[.085,.331,.407,.385],None)
    cm=LinearSegmentedColormap.from_list('sea_level',['#5181a8','#a8d7df','#f4f3e5','#e8bb78','#c9784b'])
    im=a.pcolormesh(x,y,sla*100,cmap=cm,vmin=-2,vmax=22,shading='auto')
    X,Y=np.meshgrid(x,y)
    sl=np.s_[1::4,1::4]
    q=a.quiver(X[sl],Y[sl],vel[:,:,0][sl],vel[:,:,1][sl],scale=3.1,scale_units='width',
               color=ink,width=.0045,headwidth=3.6,alpha=.93,zorder=2)
    marine(a,(89.7,94.3,-36.8,-33.95))
    location(a,92.80,-35.60,'东侧点',93.36,-35.26,rust)
    cb=f.colorbar(im,cax=f.add_axes([.116,.270,.333,.014]),orientation='horizontal',ticks=[0,5,10,15,20])
    cb.outline.set_visible(False);cb.ax.tick_params(labelsize=9,length=0,pad=5,colors=muted)
    cb.ax.set_xticklabels(['0 cm','5','10','15','20 cm'])
    note(f,.553,.755,'02    东侧点固定位置上的地转速度',13,ink,True)
    u=pd.read_csv(ROOT/'current_uncertainty.csv')
    b=axes(f,[.594,.336,.338,.367],'both')
    w=u[(u.site=='east1')&u.interval.str.startswith('D')]
    for name,color,labeltext in [('u',blue,'东西分量'),('v',teal,'南北分量')]:
        v=w[w.kind=='all'].sort_values('interval')
        xx=np.arange(8,24);yy=v[name].values;sd=v['sd_'+name].values
        b.fill_between(xx,yy-sd,yy+sd,color=color,alpha=.13,lw=0)
        b.plot(xx,yy,color=color,lw=2.3)
        other=w[w.kind=='smooth'].sort_values('interval')
        b.plot(xx,other[name],color=color,lw=1.25,ls=(0,(3,3)))
        label(b,15,.164 if name=='v' else -.305,labeltext,10,color,True,ha='center')
    b.axhline(0,lw=1,c=muted,zorder=2)
    b.set(xticks=[8,11,14,17,20,23],yticks=[-.3,-.2,-.1,0,.1,.2],ylim=(-.33,.203),xlim=(8,23))
    note(f,.593,.278,'实线为主模型，虚线为另一种平滑方式',10,ink)
    note(f,.593,.242,'单位 m/s，向东、向北为正。横轴为 3 月日期。',10,muted)
    rule(f,.194)
    note(f,.055,.151,'留出整条轨道，用其余轨道预测坡向。沿轨两侧各约 80 km 的检验中，38 条轨道有 36 条优于只用平均海面地形。',11,ink,True)
    note(f,.055,.097,'左图箭头表示水流方向和相对速度，虚线为第七弧。右图阴影为正负 1 个条件标准差，未包括风生流、波浪和漂浮物属性。',10,muted)
    note(f,.055,.049,'NOAA RADS    /    Jason-2、CryoSat-2、SARAL    ·    IMOS 平均海面地形    ·    5 级位置与图幅据 GA 报告估计',9,muted)
    save(f,ROOT/'currents')
if __name__=='__main__':choice();ne();currents()
