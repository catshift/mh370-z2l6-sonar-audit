"""Public image coverage and uncertainty of diagram extents, in coordinates along the GA arc."""
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
import numpy as np,pandas as pd
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Rectangle
def figure():
    a=pd.read_csv(ROOT/'bins.csv')
    f=start('10   /   海底图层','35.25° 至 37° S 试验段    •    澳洲地球科学局参考弧',
      '同一块海床，换一张历史图会差多少？',
      '格内颜色表示公开资料空白占比。横轴按弧上最近点的纬度展开，纵轴为离弧的海里数。橙框标出试验段的两侧各 25 海里。',8.8)
    pal=['#e8f0ee','#cce6df','#94cfc1','#46a89b','#0c766f','#0d454a']
    cm=ListedColormap(pal)
    norm=BoundaryNorm([0,.01,.1,1,10,50,101],6)
    s=sorted(set(a.s1)|set(a.s2));r=sorted(set(a.r1)|set(a.r2))
    for x,col,title in [(.081,'blank','只看 2014–17 年四幅展示图'),(.55,'traced','再扣去 2018 年周报描图')]:
        note(f,x,.726,title,14,ink,True)
        ax=axes(f,[x,.346,.391,.326],grid=None)
        b=a.pivot(index='r1',columns='s1',values=col+'_pct')
        assert b.shape==(len(r)-1,len(s)-1)
        ax.pcolormesh(s,r,b.to_numpy().clip(0,100),norm=norm,cmap=cm,edgecolors=bg,linewidth=.55)
        ax.add_patch(Rectangle((35.25,-25),1.75,50,fill=False,color=rust,lw=2.1))
        ax.set_xticks(range(33,40))
        ax.set_yticks([-45,-25,-15,0,15,25,45])
        ax.set_ylim(45,-45)
        ax.axhline(0,c=ink,lw=.9,alpha=.7)
        value=b.loc[(b.index>=-25)&(b.index<25),(b.columns>=35.25)&(b.columns<37)]
        assert value.size==42
        q=a.query('s1>=35.25 and s2<=37 and r1>=-25 and r2<=25')
        note(f,x+.195,.265,'框内空白约 '+f'{q[col].sum():,.1f} km²',13,rust,True,ha='center')
    for j,lab in enumerate(['< 0.01%','0.01–0.1%','0.1–1%','1–10%','10–50%','≥ 50%']):
        x=.078+.146*j
        f.add_artist(Rectangle((x,.174),.032,.023,fc=pal[j],ec='none',transform=f.transFigure))
        note(f,x+.039,.185,lab,10.5,ink)
    note(f,.075,.108,'负值一般在弧的西北，正值一般在东南。框内若改用 2024 年图中历史蓝边，约余 31.8 km²。两图范围任一计入，约余 9.8 km²。',11,muted)
    note(f,.075,.052,'面积基于公开展示像素和历史示意边。图中没有扣除近期新航次，颜色不代表实际漏扫率、目标检出率或飞机所在概率。',10.5,muted)
    save(f,ROOT/'belts')
if __name__=='__main__':figure()
