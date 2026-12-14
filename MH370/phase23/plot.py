from pathlib import Path
import sys
import pandas as pd
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
from figstyle import *
def plot():
    a=pd.read_csv(D/'photometry.csv')
    r=pd.read_csv(D/'timing.csv')
    b=a[(a.kind=='ray')&(a.zone=='strip')].sort_values('snr')
    f=start('23','2014-03-07   /   18:54–19:00 UTC','同一过境的八架航班，只有一处窄带峰值超过五倍噪声',
            '以最后的 ADS-B 记录外推 UAE435，其余七架用两条澳方空管记录内插。每条预测沿航线放宽 8 公里、两侧各 1.8 公里。',8.5)
    note(f,.055,.724,'UAE435  ·  早先七条记录各自的外推',14,ink,True)
    note(f,.551,.724,'各航班最亮峰相对局部背景的高度',14,ink,True)
    ax=axes(f,[.092,.212,.354,.43],'both')
    t=-r.timing_sec*r.from_speed*1.852/3600.
    d=-r.across
    ax.axvline(0,color=muted,ls=':',lw=1.2)
    ax.axhline(0,color=muted,ls=':',lw=1.2)
    ax.scatter(t,d,c=teal,s=62,edgecolors='white',linewidths=1.1,zorder=4)
    ax.scatter([0],[0],marker='*',c=rust,s=230,edgecolors='white',zorder=5)
    ax.set(xlim=(-1.03,.25),ylim=(-.42,.58),xticks=[-1,-.75,-.5,-.25,0,.25],yticks=[-.4,-.2,0,.2,.4])
    ax.set_xlabel('沿航线相对亮点的位置（公里）',fontproperties=font(11),color=muted)
    ax.set_ylabel('垂直航线的偏移（公里）',fontproperties=font(11),color=muted)
    ax.plot([t[0],-.735], [d[0],-.16],color=teal,lw=1)
    label(ax,-.94,-.21,'最后一条记录',11,teal,True)
    label(ax,-.94,-.306,'外推 160 秒，落后约 0.79 公里',10,muted)
    label(ax,-.86,.435,'七次外推的横向距离均不足 0.24 公里',11,teal,True)
    label(ax,.012,-.118,'亮点',11,rust,True,ha='center')
    bx=axes(f,[.644,.212,.292,.43],'x')
    yy=np.arange(len(b))
    for i,v in enumerate(b.itertuples()):
        c=rust if v.flight=='UAE435' else blue
        bx.barh(i,v.snr,color=c,height=.47,zorder=3)
        label(bx,v.snr+.085,i,f'{v.snr:.2f}',10,c,True,va='center')
    bx.axvline(5,color=muted,ls='--',lw=1.2)
    bx.set(xlim=(0,6.45),ylim=(-.5,len(b)-.5),xticks=range(7))
    bx.set_yticks(yy,[f'{v.flight}   {v.model}' for v in b.itertuples()])
    bx.set_xlabel('局部稳健噪声的倍数',fontproperties=font(11),color=muted)
    note(f,.055,.082,'UAE435 已在截图标注，七条记录属于同一架空客 A380。其余七架没有达到门槛，天气、视角和时标都会影响检出。',11,ink)
    note(f,.055,.038,'来源   CAPTION 2025、FlightAware、World Bank Light Every Night、NOAA / NCEI、ERA5。各点是测量结果，不能单独判定光源身份。',10,muted)
    save(f,D/'aircraft')
if __name__=='__main__':plot()
