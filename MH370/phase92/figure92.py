"""Draw selected forward integrations using saved columns only."""
import sys
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
import numpy as np
import pandas as pd
from figstyle import *
from pyproj import Transformer
def plot():
    a=pd.read_csv(P/'track.csv.gz')
    v=pd.read_csv(P/'initial.csv').iloc[-1]
    k=pd.read_csv(P/'fine.csv').set_index('case')
    pre=pd.read_csv(P.parent/'phase91'/'track.csv.gz').query('ref==3 and seconds>=22769.416 and seconds<22777.443')
    tr=Transformer.from_crs('EPSG:4326',f'+proj=aeqd +ellps=WGS84 +lon_0={v.x} +lat_0={v.y} +units=m',always_xy=True)
    def pos(x,y):return np.array(tr.transform(np.array(x),np.array(y)))/1000
    f=start('92','2014.03.08   UTC     /     末次发射后的正向积分','相同的最后两次通信，可以接上相距 21 公里的入水点',
        '固定到 00:19:37.443 的整条拟合航迹。突出的一对只把随后倾侧方向反过来，升力和阻力设定相同。',h=8.9)
    m=axes(f,[.068,.186,.486,.501],grid='both')
    q=axes(f,[.644,.40,.298,.288])
    note(f,.055,.742,'水平位置   /   相对末报，千米',12,ink,True)
    note(f,.614,.742,'高度   /   千米，横轴为末报后秒数',12,ink,True)
    m.set_aspect('equal',adjustable='box')
    m.set_xlim(-14.5,14.5);m.set_ylim(-18.8,2.)
    m.set_xticks([-10,-5,0,5,10]);m.set_yticks([0,-5,-10,-15])
    m.yaxis.set_major_formatter(lambda v,i:str(abs(int(v))))
    q.set_xlim(0,120);q.set_ylim(0,5.12)
    q.set_xticks([0,30,60,90,120])
    q.set_yticks([0,1,2,3,4,5])
    for case,b in a.groupby('case'):
        x,y=pos(b.x,b.y)
        m.plot(x,y,color='#b0c6ce',lw=.8,zorder=2)
        m.scatter(*pos(k.loc[case].lon,k.loc[case].lat),s=14,color='#93afb9',zorder=3)
        q.plot(b.dt,b.h/1000,color='#bed1d7',lw=.7,zorder=1)
    m.plot(*pos(np.r_[pre.lon.values,v.x],np.r_[pre.lat.values,v.y]),lw=2.7,color=ink,zorder=4)
    m.scatter(0,0,s=42,c=ink,zorder=6)
    label(m,.8,.48,'末报',11,ink,True)
    ex=[]
    for case,c,txt,side in [(788,rust,'右倾 15°',-1),(807,teal,'左倾 15°',1)]:
        b=a[a.case==case];x,y=pos(b.x,b.y)
        m.plot(x,y,color=c,lw=2.6,zorder=5)
        q.plot(b.dt,b.h/1000,color=c,lw=2.1,zorder=5)
        x,y=pos(k.loc[case].lon,k.loc[case].lat)
        ex.append([x,y])
        m.scatter(x,y,s=61,color=c,zorder=7,edgecolor=bg,lw=1)
        label(m,x-side*.2,y-1.38,txt,11,c,True,ha='center')
    m.plot(*np.array(ex).T,color=ink,lw=1,ls=(0,(3,4)),zorder=4)
    label(m,.3,-9.55,'21.38 km',12,ink,True,ha='center',bbox=dict(facecolor=bg,pad=2,edgecolor='none'),zorder=8)
    label(m,-14.3,1.1,'西',10,muted)
    label(m,14.3,1.1,'东',10,muted,ha='right')
    label(m,-14.3,-18.42,'南 ↓',10,muted)
    note(f,.616,.32,'两条曲线的落水时刻仅差 3.8 秒',13,ink,True)
    note(f,.616,.266,'升力系数 0.325，额外阻力系数 0.06。',11,muted)
    note(f,.616,.223,'即使只取无倾侧的 13 条，入水点之间',11,muted)
    note(f,.616,.181,'仍可相距 6.22 公里。',11,muted)
    note(f,.055,.098,'灰线和高亮线共 45 条，均通过约定的速度与载荷筛选。两条高亮路径取组内最远一对。',11,ink)
    note(f,.055,.055,'ERA5 风场、无推力质点模型。姿态与额外阻力未经证实，所示分布不代表概率、实际飞控响应或搜寻边界。',10,muted)
    save(f,P/'branches')
if __name__=='__main__':plot()
