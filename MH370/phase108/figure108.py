"""Common-km maps and empirical detection curves. No independent looks assumed."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from tiles108 import get
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
from figstyle import *
from matplotlib.patches import Circle
def main():
    f=start('108','Suomi NPP   /   2014-03-07   18:55 UTC','夜光点能看见，同轨红外能辨认它吗？',
            '三图对准同一海面投影，每边约 10 公里。白圈半径 1 公里。各通道独立配色，图中亮度不能跨图直接比较。',10.6)
    t=pd.read_csv(P/'lights.csv').query('target').iloc[0]
    q=pd.read_csv(P.parent/'phase18/cutout.csv.gz')
    h=(q.lon.values.reshape(29,29)[0]-t.lon)*110.85
    v=(q.lat.values.reshape(29,29)[:,0]-t.lat)*110.58
    D=q.rad.values.reshape(29,29);M=q.ir.values.reshape(29,29)-t.bg
    a=np.arange(-5,5.001,.025)
    xx,yy=np.meshgrid(a,a)
    I=get('i5',7,t.lon+xx/110.85,t.lat+yy/110.58)
    from matplotlib.colors import ListedColormap
    for i,(x,y,z,l,r,c,head,caption) in enumerate([
        (h,v,D,-.1,.8,'magma','夜光   DNB','辐亮度   −0.10 至 0.80 nW/(cm²·sr)'),
        (h,v,M,-.04,.04,'RdBu_r','长波红外   M15','减去背景   ±0.04 W/(m²·sr·μm)'),
        (a,a,I,295.4,297.4,ListedColormap(['#163d5b','#628695','#ba8056']),'热红外   I5','色阶中值   295.7、296.35、297.0 K')]):
        left=.084+i*.307
        note(f,left,.749,head,13,ink,True)
        ax=axes(f,[left,.397,.247,.3262],None)
        ax.pcolormesh(x,y,z,cmap=c,vmin=l,vmax=r,shading='nearest')
        ax.set(xlim=(-5,5),ylim=(-5,5),xticks=[-4,-2,0,2,4],yticks=[-4,-2,0,2,4] if not i else [])
        ax.add_patch(Circle((0,0),1,fill=False,edgecolor='white',lw=1.2))
        note(f,left,.342,caption,10,muted)
    note(f,.084,.278,'M15 暖峰达到横轴数值的海面占比（%）',12,teal,True)
    note(f,.524,.278,'把 627 K 理想热源加到中心像元',12,rust,True)
    c=pd.read_csv(P/'control.csv.gz').query('keep')
    ax=axes(f,[.084,.117,.344,.123],None)
    x=np.sort(c.upper)
    ax.plot(x,100*(len(x)-np.arange(len(x)))/len(x),color=teal,lw=2)
    ax.set(xlim=(-.015,.05),ylim=(-4,104),xticks=[-.01,0,.01,.02,.03,.04,.05],yticks=[0,50,100])
    ax.axvline(t.upper,color=rust,lw=1,ls='--')
    label(ax,.018,64,'亮点   498 / 1,105',11,rust,True)
    ax.scatter([t.upper],[498/11.05],color=rust,zorder=5)
    note(f,.084,.05,'横轴为 1 公里内峰值相对于 2–4 公里背景的增量，单位同 M15。',9,muted)
    ax=axes(f,[.524,.117,.394,.123],None)
    d=pd.read_csv(P/'recover.csv')
    for nm,k,col in [('定点','delta',rust),('1 公里内','upper',blue)]:
        u=d[(d.value==k)&(d.area>=1)]
        ax.semilogx(u.area,u.fraction*100,lw=1.6,color=col,marker='o',ms=4)
    ax.set(xlim=(.9,660),ylim=(-4,104),yticks=[0,50,100],xticks=[1,5,10,50,100,500],xticklabels=['1','5','10','50','100','500'])
    ax.minorticks_off()
    label(ax,1.3,76,'定点检出率（%）',10,rust,True)
    label(ax,1.3,51,'1 公里内检出率（%）',10,blue,True)
    note(f,.524,.05,'横轴为假设热源投影面积（m²）。使用理想单像元，不含大气损失。',9,muted)
    save(f,P/'thermal')
if __name__=='__main__':main()
