"""Draw observed and simulated approach tracks with corresponding field/metadata caveats."""
from coasts import HOME,read
from figstyle import *
import numpy as np,pandas as pd
from matplotlib.lines import Line2D
def shore(ax,coast):
    for a in coast:
        ax.fill(*a.T,color='#dce6de',edgecolor='#94a8a7',lw=.5,zorder=1)
    ax.set_xlim(37.2,55.2);ax.set_ylim(-16.2,-3.1)
    ax.set_aspect(1/np.cos(np.deg2rad(-10)))
    ax.set_xticks([40,44,48,52],['40°E','44°E','48°E','52°E'])
    ax.set_yticks([-15,-10,-5],['15°S','10°S','5°S'])
    label(ax,39.88,-4.8,'奔巴',10,ink,True,ha='left')
    label(ax,46,-15.75,'马达加斯加',10,muted,False,ha='left')
def plot():
    coast=[]
    for i,a in read():
        if i in [1,10,320,243,560] or (i<=3000 and 37<a[0,0]<55 and -16<a[0,1]<-3):
            # Simplify large coastlines in the figure only.
            import shapely
            q=shapely.Polygon(a).simplify(.005)
            coast.append(np.asarray(q.exterior.coords))
    f=start('05   /   真实漂流对照','2014 年 7 月和 9 月   ·   东非外海','两只浮标都抵达奔巴岛附近，模拟只重现其中一条主要路线',
            '从各自最后记录的 30 天前起算。青色为 NOAA 浮标，橙色为海流与波浪驱动的模拟路径。每组 4,000 条，图中等间隔选取 100 条。',9.4)
    history=pd.read_csv(HOME/'island_sample_pemba.csv.gz')
    arrivals=pd.read_csv(HOME/'restarts_pemba.csv').query("model=='stokes' and days==30").set_index('id')
    truth=pd.read_csv(HOME/'island_det_pemba.csv').query("model=='stokes'")
    for k,uid in enumerate([109201,101656]):
        off=.062+.47*k
        note(f,off,.731,['109201   /   7 月 24 日最后报告','101656   /   9 月 9 日最后报告'][k],13,ink,True)
        ax=axes(f,[off,.195,.401,.49],None)
        shore(ax,coast)
        for j,u in history[history.id==uid].groupby('j'):
            ax.plot(u.x,u.y,lw=.65,color=rust,alpha=.23,zorder=2)
        u=truth[truth.id==uid]
        ax.plot(u.obs_x,u.obs_y,color='white',lw=4,zorder=3)
        ax.plot(u.obs_x,u.obs_y,color=teal,lw=2.4,zorder=4)
        ax.scatter(*u.iloc[::20][['obs_x','obs_y']].values.T,s=24,c=teal,edgecolors='white',lw=.8,zorder=5)
        ax.scatter(u.obs_x.iloc[-1],u.obs_y.iloc[-1],marker='*',s=170,c=ink,edgecolors='white',lw=.7,zorder=6)
        label(ax,u.obs_x.iloc[0]+.15,u.obs_y.iloc[0]-.65,'起点',10,ink)
        row=arrivals.loc[uid]
        note(f,off,.145,f'{round(row.near150*row.n):,} 条靠近终点，{round(row.touch150*row.n):,} 条在附近触岸',13,teal,True)
    note(f,.062,.083,'“附近”用距最后记录位置 150 km 衡量。漂流物若先触岸或出界便停止。圆点相隔 5 天，星号是浮标最后记录。',10,muted)
    note(f,.062,.049,'NOAA GDP   /   BRAN2020 日平均海流 0.1°   /   CAWCR 表层 Stokes 漂移 0.4°   /   GSHHG   /   扩散系数 300 m²/s',10,muted)
    save(f,HOME/'pemba')
if __name__=='__main__':plot()
