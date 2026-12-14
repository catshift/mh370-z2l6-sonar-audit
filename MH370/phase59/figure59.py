"""Plot the actual samples and the consequences of across-track error."""
from pathlib import Path
import numpy as np,pandas as pd,sys
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
from figstyle import *
d=pd.read_csv(P/'fixed.csv.gz')
a=pd.read_csv(P/'phase.csv.gz').query("group=='Q01' and obj==2 and h==125 and not slant")
f=start('59','深拖侧扫    /    37.725°S    88.416°E','同一处陡坡，测线移动 500 米就会改变判断',
        'Q01 的 4,208 个低值样点固定不动。试算最近的测线从哪里经过，比较两份水深资料是否都给出遮挡。',8.6)
note(f,.058,.719,'A   原图样点与推测的测线',13,ink,True)
ax=axes(f,[.088,.236,.276,.415],grid='y')
ax.scatter(d.across,d.along,c=teal,s=4,lw=0)
y=np.linspace(-180,1200,20)
for u,col in [(0,blue),(-500,rust)]:
    ax.plot(-336.44+.0136*y+u,y,lw=2.2,color=col,ls='--' if u else '-')
ax.set(xlim=(-1030,310),ylim=(-180,1200),xticks=[-1000,-500,0],yticks=[0,500,1000])
label(ax,-800,785,'偏移后',11,rust,True)
label(ax,-286,1030,'反推位置',11,blue,True)
note(f,.087,.155,'局部横向和沿线距离（米）',11,muted)
note(f,.445,.719,'B   两套地形都不能直视的样点数',13,ink,True)
b=axes(f,[.479,.236,.458,.415])
b.axvspan(-100,100,color='#d0e9e5')
for j,(angle,v) in enumerate(a.groupby('heading')):
    b.plot(v['shift'],v.hidden,color=teal if j==1 else '#7896a6',lw=2.7 if j==1 else 1.3,
        ls='-' if j==1 else '--',zorder=3 if j==1 else 2)
b.scatter([-500,0],[4050,0],s=64,c=[rust,blue],edgecolor=bg,zorder=5)
b.set(xlim=(-850,825),ylim=(-200,4600),xticks=[-750,-500,-250,0,250,500,750],yticks=[0,1000,2000,3000,4000])
label(b,-452,4020,'4,050 个',12,rust,True)
label(b,0,460,'0 个',12,blue,True,ha='center')
label(b,155,2280,'实线  53.78°',11,teal,True)
label(b,155,1790,'虚线  航向偏差 ±3°',11,muted)
label(b,155,1300,'浅色带  横移 ±100 米',11,muted)
note(f,.48,.155,'相对反推位置的横移（米）',11,muted)
note(f,.056,.067,'假设线距 1,700 米、仪器离底 125 米、目标高 2 米。能直视不保证能识别，推测测线仍需原始导航核实。',11,muted)
save(f,P/'phase_test')
