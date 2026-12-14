"""Two-scale comparison of the actual paired floats and the interval problem."""
from pathlib import Path
import sys,numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from figstyle import *
def main():
    a=pd.read_csv(HERE/'local.csv')
    a=a.query("qc and drogue_state=='both' and r0<=1")
    obs=pd.read_csv(HERE/'case_hourly.csv.gz')
    f=start('41  /  42','NOAA GDP   ·   1979–2023','初距不到一公里，十五天后既有重聚，也有远离',
             '左图追踪南印度洋四对浮标。右图只统计两枚浮标在整个观察期内都有水帆、轨迹完整且通过复核的组合。',8.8)
    ax=axes(f,[.074,.235,.50,.44],'y')
    note(f,.075,.73,'同一实验的四对实例',14,ink,True)
    note(f,.075,.687,'小时插值距离，公里',10,muted)
    ax.set_xlim(0,15.6);ax.set_ylim(0,230)
    ax.set_xticks(range(0,16,3));ax.set_yticks([0,50,100,150,200])
    ax.axhline(117.21465,color=muted,ls=(0,(4,4)),lw=1)
    label(ax,.35,122,'12 个标记的最大间距 117.2 km',9.5,muted)
    for no,col in [(101705,rust),(109331,blue),(101711,teal),(101706,amber)]:
        q=obs[obs.id1==no]
        assert len(q)==361
        ax.plot(q.hour/24,q.distance,color=col,lw=1.7)
        end=q.distance.iloc[-1]
        ax.scatter([15],[end],s=18,color=col,zorder=3)
        label(ax,15.25,end,f'{end:.1f}',9.3,col,True,va='center',clip_on=False)
    note(f,.327,.164,'从首次同时观测起算的天数',10,muted,ha='center')
    note(f,.646,.73,'第 15 天的分离距离',14,ink,True)
    note(f,.646,.687,'六小时资料。按每个组合统计，分母含共享浮标。',10,muted)
    head=['范围','组合','小于 1 km','超过 150 km']
    xx=[.645,.779,.859,.955]
    for x,s in zip(xx,head):note(f,x,.626,s,10,muted,True,ha='left' if x==xx[0] else 'right')
    q=pd.read_csv(HERE/'summary.csv').query("sample=='start' and limit==1 and subset=='main'").set_index('area')
    for y,(name,tag) in zip([.56,.49,.42],[('南印度洋','SIO'),('南纬 20°–45°','South'),('全球','global_all')]):
        v=q.loc[tag]
        for x,s,c in zip(xx,[name,f'{v.n:,.0f}',f'{v.u1:.0f}',f'{v.o150:.0f}'],[ink,ink,teal,rust]):
            note(f,x,y,s,11,c,True,ha='left' if x==xx[0] else 'right')
    f.add_artist(plt.Line2D([.646,.954],[.364,.364],lw=1,color=fog,transform=f.transFigure))
    note(f,.646,.313,'南印度洋 67 对只涉及 18 组',12,teal,True)
    note(f,.646,.262,'其中 53 对来自 2023 年 5 月的同一批次。',10,ink)
    note(f,.646,.217,'2 至 4 月没有符合条件的成对样本。',10,ink)
    note(f,.646,.172,'这些结果不能直接给出海面残骸的离散概率。',10,ink)
    note(f,.055,.07,'左图选取三对超过 150 公里的实例和一对重聚对照。四对均于 2012 或 2013 年在 105°E 附近投放。两种时间分辨率使用同一批观测。',10,muted)
    save(f,HERE/'drifter_pairs')
if __name__=='__main__':main()
