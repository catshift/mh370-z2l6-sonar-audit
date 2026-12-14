"""Illustrate one exceptionally good but grid-sensitive temperature match."""
from replay_paths import *
from figstyle import *
from matplotlib.lines import Line2D
from coasts import read
def example():
    q=pd.read_csv(HOME/'paths.csv')
    p=q[q.fit=='recorded'].nsmallest(1,'score').iloc[0]
    assert p.id=='R39'
    paths=pd.read_csv(HOME/'daily_paths.csv.gz').query('id==@p.id')
    s=pd.read_csv(HOME/'temperature_paths.csv.gz').query('id==@p.id')
    f=start('05   /   留尼汪','模拟案例 R39    ·    2015 年 5 月 29 日至 7 月 29 日',
        '海温曲线很接近，最后两个月却漂向不同地点',
        '同一条从第七弧附近 32°S 出发的模拟路径。前 447 天相同，之后只加密海流和风浪网格。深色路径的随机扰动与橙色路径完全相同。',9.5)
    note(f,.056,.738,'01     两次推算的末段轨迹',13,ink,True)
    note(f,.668,.738,'02     粗网格与壳板记录',13,ink,True)
    a=axes(f,[.085,.345,.528,.335],'both')
    for number,b in read():
        if number in (183,218,320):
            a.fill(b[:,0],b[:,1],color='#c2d8cb',edgecolor='#4f7567',lw=.9,zorder=2)
    j=paths[paths.step=='common'].iloc[-1]
    for tag,c in [('fine',rust),('coarse',blue)]:
        z=paths[paths.step==tag]
        xx,yy=np.r_[j.lon,z.lon],np.r_[j.lat,z.lat]
        a.plot(xx,yy,color=c,lw=2,solid_capstyle='round')
        a.scatter(xx[10::10],yy[10::10],s=30,color=c,zorder=4,edgecolor=bg,lw=.7)
        a.scatter(xx[-1],yy[-1],s=75,marker='X',color=c,edgecolor=bg,lw=.9,zorder=6)
    a.scatter(j.lon,j.lat,s=62,color=ink,zorder=5)
    a.set(xlim=(51.25,67.15),ylim=(-25.7,-19.3),xticks=[52,55,58,61,64,67],yticks=[-25,-23,-21])
    a.set_xticklabels([f'{v}°E' for v in [52,55,58,61,64,67]])
    a.set_yticklabels(['25°S','23°S','21°S'])
    a.set_aspect(1/np.cos(np.deg2rad(22)))
    label(a,51.45,-22.42,'加密后仍在海上',10,rust,True)
    label(a,54.72,-21.38,'留尼汪',10,blue,True,ha='right')
    label(a,57.65,-19.85,'毛里求斯',9,muted,ha='center')
    label(a,65.90,-25.45,'第 447 天',10,ink,True,ha='right')
    note(f,.087,.302,'×    粗网格触岸，距参考点 10.8 km',11,blue,True)
    note(f,.366,.302,'×    加密后终点距参考点 385 km',11,rust,True)
    b=axes(f,[.684,.365,.252,.301])
    w=s[s.age=='archive155']
    anchors=s[s.age=='archive49']
    b.plot(-w.days_before,w.reference,color=muted,lw=1.0)
    b.scatter(-anchors.days_before,anchors.reference,color=ink,s=12,zorder=4)
    b.plot(-w.days_before,w.sst,color=blue,lw=2)
    b.set(xlim=(-154,0),ylim=(21.7,27.7),xticks=[-150,-100,-50,0],yticks=[22,24,26])
    b.set_xticklabels(['150','100','50','0'])
    b.set_yticklabels(['22°C','24°C','26°C'])
    note(f,.823,.303,'距模拟触岸的天数',10,muted,False,ha='center')
    note(f,.679,.235,'●   壳板温度锚点',10,ink,True)
    note(f,.82,.235,'━   卫星海温',10,blue,True)
    f.add_artist(Line2D([.055,.94],[.205,.205],color=fog,lw=1.5,transform=f.transFigure))
    note(f,.055,.156,'24 条',18,ink,True)
    note(f,.163,.16,'两次粗网格模拟中满足上岸时间、近岸位置和两项温度条件的路线。加密后，没有一条保留全部条件。',11,ink)
    note(f,.055,.105,'按两项误差中较大的一项排序，选取误差最小的案例。两项指标来自同批壳板数据。地图上小圆点相隔 10 天，连线为每日位置。',10,muted)
    note(f,.055,.056,'BRAN2020   ·   CAWCR Wave Hindcast   ·   GSHHG 2.3.7   ·   NOAA OISST   ·   Al-Qattan et al. 2023 / Herbert v4   ·   漂流模拟',9,muted)
    save(f,HOME/'grid_replay')
if __name__=='__main__':example()
