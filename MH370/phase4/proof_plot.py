"""Visual, georeferenced cross-check of Figure S4, Movie S1, and tabulated trajectories."""
from compare_plot import *
from movie_check import SST,extract
def movie():
    m=pd.read_csv(HOME/'movie_points.csv')
    p=m.query('id==2632 and trusted')
    x,y,_=sample('Feb25')
    ix=2631
    x=x[ix,::2];y=y[ix,::2]
    k=p.k.to_numpy()
    sea=SST()
    a=sea(354+k,p.lat.to_numpy(),p.lon.to_numpy())
    b=sea(354+np.arange(155),y,x)
    v=dict(extract())[ix+1]
    f=start('04  /  04','公开档案复核     •     蓝色轨迹 2632',
        '动画里的位置能解释图中海温，同号轨迹文件的偏差更大',
        '从动画逐日读取经纬度，用 NOAA 海温格点复查论文图 S4。该图的彩线是模拟水温，和藤壶实测重建曲线含义不同。')
    note(f,.055,.715,'A    同一个编号对应的两条路线',13,ink,True)
    note(f,.547,.715,'B    用另一套海温资料查验图中温度',13,ink,True)
    g=axes(f,[.09,.30,.395,.35],'both')
    t=axes(f,[.585,.302,.355,.346],'both')
    g.set_xlim(50,79);g.set_ylim(-33,-17)
    g.set_yticks([-32,-28,-24,-20],['32°S','28°S','24°S','20°S'])
    g.set_xticks([55,60,65,70,75],['55°E','60°E','65°E','70°E','75°E'])
    g.set_aspect(1/np.cos(np.deg2rad(25)))
    th=np.linspace(0,2*np.pi,100)
    g.fill(55.5+2.12*np.cos(th),-21.1+1.98*np.sin(th),color=fog)
    g.scatter([55.5],[-21.1],s=50,marker='*',c=ink,zorder=8)
    label(g,55.5,-18.35,'留尼汪',10,ink,ha='center')
    g.plot(x,y,lw=1.75,c=rust)
    g.plot(p.lon,p.lat,lw=1.75,c=blue)
    g.scatter([p.lon.iloc[0],x[0]],[p.lat.iloc[0],y[0]],color=[blue,rust],edgecolor='white',s=50,zorder=6)
    g.scatter([p.lon.iloc[-1],x[-1]],[p.lat.iloc[-1],y[-1]],color=[blue,rust],marker='s',s=25,zorder=6)
    label(g,67.3,-28.75,'动画',11,blue,True)
    label(g,70.8,-19.9,'CSV',11,rust,True)
    t.plot(b,c=rust,lw=1.35)
    t.plot(k,a,c=blue,lw=1.55)
    t.scatter(np.arange(155),v,s=8,c=ink,zorder=7)
    t.set_xlim(-3,157);t.set_ylim(21,30)
    t.set_yticks([21,23,25,27,29],['21°C','23°C','25°C','27°C','29°C'])
    t.set_xticks([0,38,76,114,154],['2/25','4/04','5/12','6/19','7/29'])
    note(f,.054,.216,'■   动画可读部分，最近距岛心约 183 公里',11,blue,True)
    note(f,.054,.163,'■   公开 CSV 同编号，最近距岛心约 258 公里',11,rust,True)
    note(f,.55,.216,'黑点为从图 S4 蓝线读出的温度。两个来源有 128 天可比。',10,ink)
    note(f,.55,.163,'沿动画坐标的均方根误差为 0.35°C，同号 CSV 为 2.04°C。',10,ink)
    note(f,.055,.061,'来源    Herbert (2023) v4、NOAA PSL OISST    /    浅色圆为 220 公里。动画蓝线从第 5 天起可分辨。仅供非商业研究。',10,muted)
    save(f,HOME/'proof')
if __name__=='__main__':movie()
