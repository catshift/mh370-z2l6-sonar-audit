"""Two different questions: was the pulse detected and where was the estimate?"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
from figstyle import *
def run():
    a=pd.read_csv(P/'injection.csv')
    a=a.query('kind=="all" and src==dest and S==6')
    grids=['original','arc93']
    f=start('94','海洋传播    /    合成信号注入','改变搜索网格，最明显的差别是位置误差',
       '同一批波形、同一门槛，各放置 93 个节点。信号在澳方参考弧上时，新网格多检出 57 例。反过来也有原布点占优的情况。',h=8.5)
    note(f,.056,.725,'模拟源点',12,ink,True)
    note(f,.263,.725,'检出数   /   每类 576 次',12,ink,True)
    note(f,.607,.725,'检出后的位置误差中位数   /   km',12,ink,True)
    names=[('box','原网格附近'),('arc','时延弧'),('GA','澳方参考弧'),('end','46 个末段算例')]
    for k,(name,txt) in enumerate(names):
        h=.642-.094*k
        note(f,.056,h,txt,12,ink,True if name=='GA' else False)
        q=a[a.src==name].set_index('model').loc[grids]
        for off,c,u,n in zip([.0165,-.0165],[rust,teal],q.med_km,q['count']):
            for left,value,span,mult,lab in [(.265,n,.211,576,str(n)),(.608,u,.248,120,f'{u:.1f}')]:
                w=value/mult*span
                f.add_artist(plt.Rectangle((left,h+off-.0088),span,.0176,transform=f.transFigure,fc='#e2eaeb',lw=0))
                f.add_artist(plt.Rectangle((left,h+off-.0088),w,.0176,transform=f.transFigure,fc=c,lw=0))
                note(f,left+span+.015,h+off,lab,11,c,True)
    note(f,.056,.25,'■  原公开研究的三条圆弧',12,rust,True)
    note(f,.366,.25,'■  沿 00:19:29 等时延弧重新分布',12,teal,True)
    note(f,.056,.168,'每组 12 个对照日，网络信噪参数 6，每四例随机阻断一座岛。位置误差只计算通过门槛的部分。',11,ink)
    note(f,.056,.104,'节点数相同不能保证虚警率相同。这里只比较布点的影响，不能据此标定真实入水声能或画出定位误差圈。',11,muted)
    note(f,.056,.055,'波形取自 EarthScope 的 II、IU、G 台网。检测器据 R. Pinho，Zenodo 25166826，CC BY 4.0，独立实现。',9,muted)
    save(f,P/'injections')
if __name__=='__main__':run()
