from pathlib import Path
import sys,numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from figstyle import *
a=pd.read_csv(HERE/'buoy_scores_primary.csv')
b=pd.read_csv(HERE/'buoy_errors_primary.csv')
b=b[(b.days==154)&b['all'].notna()]
f=start('04A','浮标盲测    /    2014.12 – 2015.07','知道终点和沿途水温，能反推多远？','隐藏真实起点。用同一组回溯路径，分别比较全部路径与海温最匹配的 5%。每个时长，每个浮标只用一次。')
note(f,.055,.72,'起点误差中位数  /  公里',14,ink,True)
note(f,.562,.72,'154 天回溯  /  每点代表一个浮标',14,ink,True)
ax=axes(f,[.10,.258,.37,.397])
ax.set_ylim(0,900)
ax.set_yticks(range(0,901,200))
ax.set_xticks([0,1,2],['45 天  ·  80 个','90 天  ·  63 个','154 天  ·  42 个'],fontproperties=font(11))
for h,(k,col,title) in enumerate([('all',muted,'不使用海温'),('absolute',teal,'使用海温'),('reverse',rust,'海温倒序')]):
    y=a[a.method==k].km.to_numpy()
    x=np.arange(3)+(h-1)*.23
    ax.bar(x,y,width=.198,color=col)
    for xp,yp in zip(x,y):label(ax,xp,yp+15,f'{yp:.0f}',10,col,True,ha='center')
    note(f,.105+h*.129,.172,'■  '+title,11,col,True)
ax.set_xlim(-.55,2.55)
ax=axes(f,[.601,.258,.335,.397],grid='both')
v=b['all'].to_numpy()
w=b.absolute.to_numpy()
m=max(1750,np.ceil((max(v.max(),w.max())+45)/250)*250)
ax.plot([0,m],[0,m],lw=1.1,color=muted,linestyle='--')
for mask,col in [(v>w,teal),(v<=w,rust)]:
    ax.scatter(v[mask],w[mask],s=46,color=col,edgecolors='white',lw=.7,alpha=.9,zorder=4)
ax.set_xlim(0,m)
ax.set_ylim(0,m)
ax.set_yticks(np.arange(0,m+1,500))
ax.set_xticks(np.arange(0,m+1,500))
ax.set_xlabel('不使用海温时的误差（公里）',fontproperties=font(11),color=muted,labelpad=8)
ax.set_ylabel('使用海温时的误差（公里）',fontproperties=font(11),color=muted,labelpad=8)
label(ax,.04*m,.865*m,'误差增大  11 个',11,rust,True)
label(ax,.64*m,.085*m,'误差减小  31 个',11,teal,True)
note(f,.055,.095,'把 154 天的海温倒序仍可能保留季节和纬度信息。倒序对照的改善量区间跨过零。仅 7 个浮标用正常序列能定位到 150 公里内。',11,ink)
note(f,.055,.045,'NOAA GDP 六小时浮标、NOAA PSL 海温与风、BRAN2020 表层流。扩散系数为 300 平方米每秒。实测温度与分析场共享部分观测。',10,muted)
save(f,HERE/'buoy_skill')
