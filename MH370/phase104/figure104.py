"""Display seed-level units; no smoothing or load-weighted dot counts."""
from pathlib import Path
import sys,pandas as pd,numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
from figstyle import *
from matplotlib.patches import Rectangle
def run():
    d=pd.read_csv(P/'seeds.csv').query('offset>0')
    old=pd.read_csv(P.parent/'phase103'/'rank.csv').iloc[:10]
    f=start('103–105','Zenodo 25172634   /   64 次完整重拟合','一亿次抽样可以复现，首选方格经不起更换优化起点',
            '每个圆代表一轮的头名，重合时圆放大。浅灰方块为原前十，橙色星号为原第一名 SQ01。两图坐标范围相同，单位为海里。',9.6)
    for k,(goal,color,lab) in enumerate([(240,blue,'原模型  240 Hz'),(252,teal,'改用通信日志  252 Hz')]):
        x=.078+k*.46
        u=d[d.goal==goal]
        v=u.groupby(['s_win','d_win']).size().reset_index(name='n')
        note(f,x,.735,lab,13,color,True)
        note(f,x+.398,.735,f'32 轮  /  {len(v)} 个不同头名',11,ink,True,ha='right')
        ax=axes(f,[x,.456,.398,.23],'both')
        ax.axhline(0,color=muted,lw=1,ls='--')
        for h in old.itertuples():
            s=h.i*10-355;c=h.j*10-75
            ax.add_patch(Rectangle((s-5,c-5),10,10,ec='#99a6af',lw=.6,fc='#b7c1cc',zorder=2))
        ax.scatter(v.s_win,v.d_win,s=44*v.n,color=color,ec='white',lw=.7,zorder=3)
        ax.scatter(255,65,s=215,c=rust,marker='*',ec='white',lw=.8,zorder=4)
        ax.set(xlim=(-165,410),ylim=(-80,130),xticks=[-100,0,100,200,300,400],yticks=[-50,0,50,100])
        label(ax,-148,7,'第七弧',9,muted)
        label(ax,-150,109,'横距',9,muted)
        label(ax,390,-68,'沿弧向北  →',9,muted,ha='right')
        note(f,x,.391,'原首位在新结果的名次',10,muted)
        note(f,x+.399,.391,'中位数  '+str(int(u.sq01_rank.median())),12,color,True,ha='right')
        q=axes(f,[x,.22,.398,.124],None)
        q.set_xscale('log')
        q.set(xlim=(.93,1400),ylim=(0,34),yticks=[],xticks=[1,10,100,1000],xticklabels=['1','10','100','1,000'])
        q.minorticks_off()
        q.spines['left'].set_visible(False)
        q.axvspan(.93,10,facecolor='#fae9df')
        q.axvline(u.sq01_rank.median(),color=color,lw=1.15,ls='--',alpha=.8)
        a=np.sort(u.sq01_rank)
        q.scatter(a,np.arange(1,len(u)+1),s=24,c=np.where(a<=10,rust,color),lw=.35,ec='white')
        label(q,1.29,25,'前十',10,rust,True)
        label(q,1.29,16,'1 / 32',12,rust,True)
        note(f,x,.14,'头名距 SQ01 的距离中位数',10,muted)
        note(f,x+.398,.14,f'{u.shift_km.median():.0f} km',14,color,True,ha='right')
    note(f,.076,.07,'每种读数各 32 个新起点，不含原种子。只改变 00:10:59.928 的一项频偏。两组均无一次由 SQ01 居首。名次不能换算成坠机概率。',10,muted)
    save(f,P/'seeds')
if __name__=='__main__':run()
