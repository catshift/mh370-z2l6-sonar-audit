"""Figures read only the summaries in the repository."""
import numpy as np,pandas as pd,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def bands():
    f=start('09   /   海面搜寻','01    漂移起点与逐日搜索区','南纬 35°–37° 一带，漂浮物可能绕过早期搜索区',
        '横轴沿澳大利亚地球科学局的第七弧参考线展开，取法向各 45 海里。每个四分之一度内各起点等权。',9.2)
    a=axes(f,[.088,.38,.845,.32])
    p=pd.read_csv(ROOT/'profiles.csv.gz').query("seed==90370 and h==.25 and K==0 and model=='low'")
    q=pd.read_csv(ROOT/'block_profiles.csv.gz').query("zone=='centre' and length==28").groupby(['field','south']).hit.mean().reset_index()
    r=q.groupby('south').hit.agg(['min','median','max'])
    z=p.groupby('south').one.median()
    s=r.index
    a.axvspan(35.25,37,facecolor='#f8e7d6',lw=0)
    a.fill_between(s,100*r['min'],100*r['max'],color='#abdad5',lw=0)
    a.plot(s,100*r['median'],lw=2.4,c=teal)
    a.plot(s,100*z,lw=1.6,c=ink,ls='--')
    a.set_xlim(25,40.5);a.set_xticks(np.arange(25,41))
    a.set_ylim(-1,101);a.set_yticks([0,25,50,75,100],['0','25%','50%','75%','100%'])
    label(a,36.14,80,'事后选段',11,rust,True,ha='center')
    label(a,36.14,62,'35.25°–37°S',10,rust,ha='center')
    note(f,.086,.748,'曾进入当天搜索区的比例',12,ink,True)
    note(f,.39,.748,'实测误差段 · 七组范围及中位数',11,teal,True)
    note(f,.722,.748,'虚线   无扰动中位数',11,ink)
    note(f,.935,.31,'参考弧上的南纬（度）',10,muted,ha='right')
    for j,(lo,hi) in enumerate([(26,32.5),(32.5,34),(34,38),(38,40)]):
        x=.089+j*.22
        t=q[(q.south>=lo)&(q.south<hi)].groupby('field').hit.mean()*100
        note(f,x,.246,f'{lo:g}°–{hi:g}°S',12,muted)
        note(f,x,.185,f'{t.min():.1f}–{t.max():.1f}%',19,teal,True)
    note(f,.088,.086,'下方为事先划定的四段。采用 1.2% 顺风及每 7 天重抽一次的浮标误差。区域相交不能换算成发现或坠落概率。',11,muted)
    save(f,ROOT/'profiles')
def validation():
    f=start('09   /   海面搜寻','02    整只浮标留出检验','保留连续几天的漂移误差，预测范围更接近实测',
       '用其他浮标的连续误差段预报被留出的浮标。取 14、21、28、35 天及七组输入的等权平均。',9.2)
    b=pd.read_csv(ROOT/'block_summary.csv').query("days>=14").groupby('length').mean(numeric_only=True).loc[[1,4,12,28,56,212,-250,-1000]]
    names=['6 小时','1 天','3 天','7 天','14 天','全程','扩散 250','扩散 1000']
    a=axes(f,[.15,.225,.315,.46],'x')
    c=axes(f,[.59,.225,.315,.46],'x')
    for ax,step,values,fmt,right in [(a,[0,50,100,150],b.energy,'{:.1f}',213),(c,[0,25,50,75,100],b.cover90*100,'{:.1f}%',112)]:
        ax.set_xlim(0,right);ax.set_ylim(7.6,-.6);ax.set_yticks([]);ax.set_xticks(step)
        if ax==c:ax.axvline(90,lw=1.4,c=rust,ls='--',zorder=4)
        for j,(name,v) in enumerate(zip(names,values)):
            color=teal if j==3 else (blue if j<6 else muted)
            label(ax,-3,j,name,11,ink,j==3,ha='right',va='center')
            ax.barh(j,v,height=.47,color=color,alpha=1 if j==3 else .57)
            label(ax,v+right*.017,j,fmt.format(v),10,color,j==3,va='center')
    note(f,.15,.742,'能量分数（km）   越低越好',13,ink,True)
    note(f,.59,.742,'90% 预测圈内的实测比例',13,ink,True)
    note(f,.085,.121,'6 小时相当于打散每次修正，7 天保留一周内的连续偏移。下两行改用随机扩散，系数单位 m²/s。',11,muted)
    note(f,.085,.072,'误差来自同一海季的 NOAA 漂流浮标。段长根据同一套检验选取，覆盖率会偏乐观，也不能直接外推到飞机零件。',11,muted)
    save(f,ROOT/'validation')
if __name__=='__main__':bands();validation()
