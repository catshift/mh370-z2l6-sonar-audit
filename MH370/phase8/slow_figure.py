"""Plot low-Mach full fits and grouped point forecasts using saved summaries."""
import numpy as np,pandas as pd,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def main():
    d=pd.read_csv(ROOT/'slow_windows.csv')
    rows=['22-25.5','26-30.5','31-33.5','34-36.5','37-39.5','40-41']
    f=start('08   /   航迹反例','速度、高度及留出检验','能贴合全部记录的北段路线，删掉记录后表现怎样？',
        '比较相同纬度段内两种假设，均允许在 21:10 左右调整一次航迹。越靠左，误差越小。横轴都是对数刻度。',9.3)
    a=axes(f,[.155,.27,.302,.41],'y')
    c=axes(f,[.608,.27,.302,.41],'y')
    for ax,col,ticks in [(a,'score',[4,6,10,15,25]),(c,'square',[3,5,10,20,40,80])]:
        ax.set_xscale('log')
        ax.set_xlim((3.5,38) if ax==a else (2.6,135))
        ax.set_xticks(ticks,[str(t) for t in ticks])
        ax.minorticks_off()
        ax.set_yticks(range(6),[i.replace('-','–')+'°S' for i in rows]);ax.set_ylim(5.5,-.5)
        ax.axhspan(.55,1.45,color='#f8e7d6',zorder=-2)
        for tag,colr,dy in [('angle1',teal,-.138),('both1',blue,.138)]:
            w=d[d.family==tag].set_index('band').loc[rows,col].values
            ax.scatter(w,np.arange(6)+dy,s=52,c=colr,zorder=3,edgecolor=bg,lw=.5)
            for j,r in enumerate(w):
                label(ax,r*(1.06 if ax==a else 1.12),j+dy,f'{r:.2f}',9,colr,True,va='center')
    note(f,.155,.735,'全数据拟合分',13,ink,True)
    note(f,.608,.735,'逐窗预测误差平方和',13,ink,True)
    note(f,.13,.18,'●   只改向',12,teal,True)
    note(f,.322,.18,'●   改向并调速',12,blue,True)
    note(f,.605,.18,'浅橙色区间包含 29.5° 与 30.5° 两个反例。',11,rust)
    note(f,.076,.088,'每次扣掉一个通信窗口，重新选择后预测，共 13 个标准化残差。分组长度不同，改向时刻已参考过数据，两列不能相减。',11,muted)
    save(f,ROOT/'slow')
if __name__=='__main__':main()
