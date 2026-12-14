"""Show date-level maxima, not spatial trials interpreted as independent classes."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
from figstyle import *
def run():
    p=pd.read_csv(P/'peaks.csv').query('mode=="primary" and rank=="third" and shift==0')
    a=pd.read_csv(P/'profiles.csv.gz').query('mode=="primary" and rank=="third"')
    u=a[a.kind=='event'].sort_values('y',ascending=False)
    t=a[a.kind=='new'].pivot(index='y',columns='day',values='score').sort_index(ascending=False)
    e=p[p.kind=='event'].iloc[0]
    f=start('97','2–7 Hz    /    三座岛屿的测震仪','同样搜遍整条弧，25 个新对照日有 10 天更强',
      '每个位置和时刻取三站中最弱的增幅。左图每个纬度取当天最佳时刻，右图每一天只留全弧最高值。',h=8.6)
    note(f,.056,.731,'沿弧最强三站共同信号   /   dB',12,ink,True)
    note(f,.694,.731,'各日最高值   /   dB',12,ink,True)
    l=axes(f,[.079,.306,.53,.373])
    b=axes(f,[.723,.306,.215,.373],grid='x')
    x=-t.index.values
    l.fill_between(x,t.quantile(.1,axis=1),t.quantile(.9,axis=1),color='#cfdee2',alpha=.82)
    l.plot(x,t.median(axis=1),color=muted,lw=1.15)
    l.plot(-u.y,u.score,color=teal,lw=1.3)
    l.scatter(-e.y,e.score,s=52,color=rust,zorder=4,edgecolor=bg)
    l.set_xlim(25,40);l.set_xticks([25,28,31,34,37,40],labels=['25°S','28°S','31°S','34°S','37°S','40°S'])
    l.set_ylim(min(0.,u.score.min()-.2),7.4)
    label(l,-e.y,e.score+.63,f'{e.score:.3f} dB',11,rust,True,ha='center')
    z=p[p.kind=='new'].sort_values('score')
    b.axvline(e.score,color=rust,lw=1.5,zorder=2,ls=(0,(3,2)))
    b.scatter(z.score,np.arange(len(z)),c=np.where(z.score>=e.score,rust,blue),s=22,lw=0,zorder=3)
    b.set_ylim(-1.5,len(z)+1)
    b.set_xlim(2.,8.3);b.set_xticks([2,4,6,8])
    b.set_yticks([])
    label(b,e.score-.14,23.6,'3 月 8 日',10,rust,True,ha='right')
    note(f,.056,.209,'■  事发日',11,teal,True)
    note(f,.195,.209,'灰带是新增对照日逐纬度的 10%–90% 分位区间，细线为中位数。',11,muted)
    note(f,.695,.209,'由下至上按振幅排序',11,muted)
    note(f,.056,.134,'主搜索窗为 00:19:38–00:23:10 UTC，每天 160,607 个组合。最大值碰到时间窗的左端，不能据此定位。',11,ink)
    note(f,.056,.074,'原始数据来自 EarthScope，II.COCO、II.DGAR 与 G.AIS。比较同台相对能量，波形来源及水陆传播仍不确定。',10,muted)
    save(f,P/'dates')
if __name__=='__main__':run()
