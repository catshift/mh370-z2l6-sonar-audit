"""Plots for the public drift archive and the close-approach check; no cartographic basemap."""
from rerank import sample,get_t,HOME,pd,np
from chronology import profiles,age
import sys
sys.path.insert(0,str(HOME.parent))
from figstyle import *
def archive():
    x,y,temp=sample('Feb25')
    ref,days,obs=get_t()
    f=start('04  /  02','藤壶海温     •     2015 年 2 月 25 日至 7 月 29 日',
        '改变海温的时间权重，首选轨迹的起点相距约 998 公里',
        '只对末日距留尼汪岛中心 150 公里内的 188 条轨迹排名。两条线都只描述漂流的最后五个月。')
    note(f,.055,.716,'A    2 月 25 日的释放点与后续路径',13,ink,True)
    note(f,.55,.716,'B    同一条藤壶记录的两种计分方式',13,ink,True)
    m=axes(f,[.088,.313,.403,.332],'both')
    t=axes(f,[.58,.313,.36,.332],'both')
    m.set_xlim(52.6,74.1);m.set_ylim(-28,-17.6)
    m.set_xticks([55,60,65,70],['55°E','60°E','65°E','70°E'])
    m.set_yticks([-27,-25,-23,-21,-19],['27°S','25°S','23°S','21°S','19°S'])
    m.set_aspect(1/np.cos(np.deg2rad(23)))
    th=np.linspace(0,np.pi*2,181)
    m.fill(55.5+1.445*np.cos(th),-21.1+1.349*np.sin(th),color=fog)
    m.scatter([55.5],[-21.1],color=ink,s=35,marker='*',zorder=7)
    label(m,53.2,-19.1,'留尼汪',10,ink)
    for idx,co in ((35235,teal),(19850,rust)):
        j=idx-1
        m.plot(x[j],y[j],color=co,lw=1.55)
        m.scatter(x[j,0],y[j,0],s=60,zorder=8,c=co,edgecolor='white')
        m.scatter(x[j,-1],y[j,-1],s=28,c=co,zorder=5,marker='s')
        t.plot(np.arange(155),temp[j,::2],color=co,lw=1.5)
    label(m,69.5,-18.9,'35235',11,teal,True)
    label(m,66.18,-26.06,'19850',11,rust,True)
    t.plot(ref,color=ink,lw=1.4)
    t.scatter(days,obs,color=ink,s=13,zorder=6)
    t.set_xlim(-3,157);t.set_ylim(22.25,29)
    t.set_xticks([0,38,76,114,154],['2/25','4/04','5/12','6/19','7/29'])
    t.set_yticks([23,25,27,29],['23°C','25°C','27°C','29°C'])
    note(f,.056,.214,'●   35235     等权比较 155 个日值，排名第 1',12,teal,True)
    note(f,.056,.162,'●   19850     等权比较 49 个输入日期，排名第 1',12,rust,True)
    note(f,.551,.214,'深蓝点为资料中的输入日期，连线含插值。',11)
    note(f,.551,.162,'换用 NOAA 海温，两种权重下的首选仍各自相同。',11)
    note(f,.055,.063,'来源    Herbert 2023 v4，HYCOM、NOAA PSL OISST    /    路径数据按公开编号绘制，圆点为起点，方块为终点。',10,muted)
    save(f,HOME/'archive_paths')
def coast():
    f=start('04  /  03','自建漂流试验     •     60,000 个初始粒子',
        '九条海温接近的轨迹，最近也离发现地参考点约 72 公里',
        '沿用第三轮的风浪近似。先在发现日前 20 天按距岛心最近时刻对齐，再以东北岸圣安德烈为参照。')
    note(f,.055,.716,'A    九个最近位置均在参照点以南',13,ink,True)
    note(f,.55,.716,'B    放宽抵达窗口带来的变化',13,ink,True)
    a=axes(f,[.095,.277,.35,.386],'both')
    b=axes(f,[.58,.303,.36,.36],'y')
    q=pd.read_csv(HOME/'shore_particles.csv.gz')
    p=q.query("original and window==20 and place=='StAndre'")
    assert len(p)==9
    th=np.linspace(0,2*np.pi,181)
    for r in (50,100,150):
        a.plot(r*np.cos(th),r*np.sin(th),color='#b2c8ce',lw=.8)
    a.scatter(0,0,marker='*',c=ink,s=98,zorder=4)
    label(a,0,12,'圣安德烈',10,ink,True,ha='center',bbox=dict(fc=bg,ec='none',pad=1))
    label(a,26,-35,'50 km',10,muted)
    label(a,41,-85,'100 km',10,muted)
    label(a,4,-163,'150 km',10,muted,ha='right')
    a.scatter(p.east,p.north,s=53,c=rust,lw=.8,edgecolor='white',zorder=6)
    a.set_xlim(-147,100);a.set_ylim(-180,36)
    a.set_xticks([-100,0,100],['100 km W','0','100 km E'])
    a.set_yticks([-150,-100,-50,0],['150 km S','100 km S','50 km S','0'])
    a.set_aspect('equal')
    g=pd.read_csv(HOME/'windows.csv').groupby('window')[['under1','anchors_lt1','n']].sum()
    xx=np.arange(len(g))
    for win,col,off in [('under1',teal,-.18),('anchors_lt1',amber,.18)]:
        b.bar(xx+off,g[win],.32,color=col)
        for x,num in zip(xx+off,g[win]):
            if num:label(b,x,num+.26,str(num),10,col,True,ha='center')
    b.set_xticks(xx,[str(i) for i in g.index]);b.set_ylim(0,10.5)
    b.set_yticks([0,3,6,9])
    note(f,.55,.225,'横轴为允许提前的天数，纵轴为温度误差低于 1°C 的条数。',10,muted)
    note(f,.55,.158,'■  155 个日值',11,teal,True)
    note(f,.711,.158,'■  49 个输入日期',11,amber,True)
    note(f,.055,.158,'位置仅代表靠近。近岸海流及岸线均未精细模拟。',11)
    note(f,.055,.065,'来源    第三轮的 BRAN2020 和 NCEP 风场，NOAA OISST。圣安德烈参考点取自 Nesterov (2018)。误差为均方根误差。',10,muted)
    save(f,HOME/'shore_test')
if __name__=='__main__':archive();coast()
