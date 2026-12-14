"""Distinguish measured eight seconds, a velocity inference, and hypothetical continuations."""
from pathlib import Path
import sys,pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def main():
    a=pd.read_csv(ROOT/'continuations.csv.gz').query("site=='S35' and kt==430 and b==180 and e1==0 and e2==0 and alt==6.096")
    f=start('08   /   最后两条信号','8.027 秒    ·    00:19 UTC','同样的两条信号，可以接上不同的入水位置',
        '在 35°S、几何高度 6,096 m、正南 430 节的例子中，由频偏推算下降率。图中各条延长线均为假设。',9.4)
    v=axes(f,[.108,.25,.308,.425])
    v.set_xlim(-1,9);v.set_xticks([0,8.027],['00:19:29.416','00:19:37.443'])
    v.set_ylim(0,26);v.set_yticks([0,5,10,15,20,25])
    c=axes(f,[.553,.25,.369,.425],'x')
    c.set_xlim(0,21);c.set_xticks([0,5,10,15,20])
    c.set_ylim(-.55,2.9);c.set_yticks([])
    labels=dict(faster5='再加速 5 秒后保持',hold='保持第二条时的下降率',halve15='15 秒内减半后保持')
    for w,k,dy in [(0,teal,.10),(136,blue,-.105)]:
        q=a[a.w1==w].set_index('case')
        p=q.loc['hold']
        h=np.array([p.rate1,p.rate2])/1000.
        v.plot([0,8.027],h,lw=2.5,marker='o',ms=8,c=k)
        for x,y in zip([0,8.027],h):
            label(v,x,y+(1.9 if x==0 else 1.),f'{round(y*1000):,}',10,k,True,ha='left' if x==0 else 'right')
        for j,(name,t) in enumerate(labels.items()):
            val=q.loc[name,'from_first']
            c.barh(j+dy,val,height=.15,color=k)
            label(c,val+.32,j+dy,f'{val:.2f}',10,k,True,va='center')
            if w==0:label(c,.04,j+.265,t,10,ink,va='bottom')
    note(f,.103,.738,'下降率（千英尺 / 分钟）',13,ink,True)
    note(f,.55,.738,'自第一条信号起的水平距离（海里）',13,ink,True)
    note(f,.098,.14,'●   不加预热偏移',11,teal,True)
    note(f,.328,.14,'●   假定预热贡献 136、130 Hz',11,blue,True)
    note(f,.096,.078,'使用两次实测频偏 182 和 −2 Hz，假定频率预补偿正常，其他误差取零。连线仅连接瞬时推算，不表示已知中间或之后的飞行状态。',10,muted)
    save(f,ROOT/'last_bursts')
if __name__=='__main__':main()
