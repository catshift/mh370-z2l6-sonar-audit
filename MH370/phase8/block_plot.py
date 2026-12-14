from pathlib import Path
import sys,numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def draw():
    q=pd.read_csv(ROOT/'block_windows.csv').query("family=='both1' and band!='all'").set_index('band').sort_index()
    d=pd.read_csv(ROOT/'block_best.csv').query("family=='both1' and band!='all'").pivot(index='band',columns='hold',values='loss_hold').loc[q.index]
    sp=pd.read_csv(ROOT/'block_spread.csv').query("family=='both1' and cut==1 and hold in ['a','b','c','d']").groupby('band')[['p10','p90','p50']].sum().loc[q.index]
    f=start('08H','2014.03.07 – 08   /   UTC','少给两段通信，哪些方案还能预测得准','南段允许一次改向和变速。每轮按其余数据选取最低训练分，画出被遮住的观测误差。横轴为误差平方和，越低越好。',8.7)
    for j in range(2):
        left=.123+j*.455
        ax=axes(f,[left,.202,.335,.45],'x')
        ax.set_xscale('log')
        ax.set_xlim(1,1.2e4)
        ax.set_xticks([1,10,100,1000,10000],['1','10','100','1,000','10,000'])
        ax.minorticks_off()
        ax.set_ylim(5.5,-.5)
        ax.set_yticks(range(6),[s.replace('-','–')+'°' for s in q.index])
        ax.axhspan(2.55,3.45,color='#deeeea',zorder=-1)
        note(f,left-.062,.718,['A    逐次遮掉一对相邻窗口','B    一次预测剩下的全部记录'][j],14,ink,True)
        note(f,left-.062,.673,['每组先预测再求和，共 13 项','截止越早，需要预测的记录也越多'][j],10.5,muted)
        for i,key in enumerate(q.index):
            if j==0:
                v=q.loc[key];w=sp.loc[key]
                ax.plot([w.p10,w.p90],[i,i],lw=4,c='#aec3cc',zorder=2,solid_capstyle='round')
                ax.plot(v.square_prior,i-.14,'o',c=blue,mfc=bg,mew=1.8,ms=7)
                ax.plot(v.square,i+.09,'o',c=teal,ms=8)
                label(ax,v.square*1.2,i+.22,f'{v.square:.1f}',10,teal,True,va='center')
            else:
                v=d.loc[key]
                ax.plot([v.from23,v.from22],[i+.09,i-.09],lw=2,color='#aec3cc')
                ax.plot(v.from23,i+.09,'o',c=teal,ms=8)
                ax.plot(v.from22,i-.09,'D',c=rust,ms=7)
        if j==0:
            note(f,left-.06,.107,'●  成对留出',11,teal,True)
            note(f,left+.035,.107,'○  单窗口留出',11,blue,True)
            note(f,left+.145,.107,'━  相近解各组分位数之和',10.5,muted)
        else:
            note(f,left-.06,.107,'●  截至 22:41，预测 4 项',11,teal,True)
            note(f,left+.154,.107,'◆  截至 21:41，预测 6 项',11,rust,True)
    note(f,.055,.047,'南纬分组沿用前一轮。灰线连接各组训练分差不超过 1 的解中，第 10 与第 90 百分位数的和。它不具有概率区间的含义。',10.5,muted)
    save(f,ROOT/'blocks')
if __name__=='__main__':draw()
