"""Training rule vs withheld observations. No log-sum or probabilities."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
import pandas as pd
import numpy as np
def run():
    q=pd.read_csv(ROOT/'rolling_scores.csv.gz')
    p=q.query("group=='both1' and not clean==1 and window=='slide'")
    f=start('08  /  移动窗口','航迹敏感性     •     374,400 组条件拟合',
      '放开改向时刻，预测还准吗？',
      '每个窗口包含 6 个纬度点，相隔 0.5°。允许一次改向和变速，每次仅按保留资料的拟合分选择航迹。纵轴越低越好。',8)
    for x,metric,title,sub in [(.078,'blocked','连续扣掉两段通信','4 组共 13 个残差'),(.556,'chain','逐段向前预测','4 次共 6 个残差')]:
        note(f,x,.713,title,15,ink,True)
        note(f,x+.38,.71,sub,11,muted,ha='right')
        ax=axes(f,[x,.267,.384,.385])
        ax.axvspan(33.87,34.13,color=fog,alpha=.8)
        ax.set_yscale('log')
        for clock,col in [(0,rust),(2110,teal)]:
            d=p[p.clock==clock].sort_values('lo')
            ax.plot(d.lo,d[metric],color=col,lw=1.9,marker='o',ms=4)
            a=d[d.lo==34].iloc[0][metric]
            ax.plot(34,a,marker='o',ms=9,c=col,mec=bg,mew=1.5)
            label(ax,34.32,a,f'{a:.1f}',11,col,True,va='center',bbox=dict(fc=bg,ec='none',pad=1.3))
        ax.set_ylim(.95,3100)
        ax.set_xlim(21.8,38.7)
        ax.set_yticks([1,3,10,30,100,300,1000,3000],labels=['1','3','10','30','100','300','1000','3000'])
        ax.minorticks_off()
        ax.set_xticks(np.arange(22,39,2))
        note(f,x+.19,.186,'窗口北端南纬度数     /     34 表示 34° 至 36.5° S',11,muted,ha='center')
    note(f,.077,.11,'●  固定 21:10 UTC',12,teal,True)
    note(f,.30,.11,'●  训练分从 5 个时刻中选择',12,rust,True)
    note(f,.077,.052,'纵轴为尺度化残差平方和，采用对数刻度。两图预测的记录不同，均保留已知终止时标和等效燃油约束。相邻窗口共享 5 个纬度点。',10.5,muted)
    save(f,ROOT/'rolling')
if __name__=='__main__':run()
