"""Reproduce the two comparison graphics from checked-in tables alone."""
from pathlib import Path
import numpy as np,pandas as pd,sys
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
import figstyle as fs
def gaps():
    d=pd.read_csv(ROOT/'phase73'/'partition.csv').query('phase==0 and rule==4 and group=="holiday"')
    g=d[['open','image','inner']].sum()
    r=pd.read_csv(ROOT/'phase72'/'radii.csv').groupby('radius')[['missing','open4','inside4']].sum()
    b=pd.read_csv(ROOT/'phase73'/'bins.csv.gz').query("name=='S34_35'")
    f=fs.start('72–73','Pinho  /  Zenodo 25164986','粗图标出的 570 平方公里中，约 15 平方公里是封闭空白',
        '沿全幅拼图的空像元能走到图外，归为开口。四幅图中任一幅有可见像元，归为有值。颜色分类只描述公开图，不能判定是否搜过。',9.0)
    cols=[fs.teal,fs.amber,fs.rust]
    ax=f.add_axes([.055,.624,.89,.077])
    v=0.
    for k,(x,c) in enumerate(zip(g,cols)):
        ax.barh([0],[x],left=v,color=c);v+=x
    ax.axis('off');ax.set_xlim(0,g.sum())
    for x,t,y,c in zip([.055,.403,.724],['通往图外','细图有值','封闭空白'],g,cols):
        fs.note(f,x,.735,f'{t}    {y:.2f} km²  /  {y/g.sum():.1%}',12,c,True)
    fs.note(f,.055,.564,'34–35°S 的 460.45 km² 分布',13,fs.ink,True)
    ax=fs.axes(f,[.083,.185,.38,.33],grid=None)
    for i,col in enumerate(cols):
        m=b[['open','filled','inner']].values.argmax(axis=1)==i
        ax.scatter(b.x[m],-b.y[m],marker='s',s=1.2 if i==0 else 3,ec='none',color=col)
    ax.set_ylim(35.04,33.96)
    ax.set_xticks([92.5,93,93.5,94],[f'{v:g}°E' for v in [92.5,93,93.5,94]])
    ax.set_yticks([34,34.5,35],[f'{v:g}°S' for v in [34,34.5,35]])
    fs.note(f,.083,.119,'每个约 200 m 粗格以占比最高的一类着色。',10,fs.muted)
    fs.note(f,.535,.564,'改变补缝半径    /    面积，km²',13,fs.ink,True)
    ax=fs.axes(f,[.567,.185,.365,.33])
    ax.plot(r.index/1e3,r.missing,c=fs.ink,marker='o',lw=2)
    ax.plot(r.index/1e3,r.inside4,c=fs.rust,marker='o',lw=2)
    ax.set(xlim=(.1,8.2),ylim=(0,745),xticks=[.5,1,2,3,4,5,6,8],yticks=[0,200,400,600])
    ax.scatter([4],[570.1],facecolor='white',edgecolor=fs.ink,lw=1.5,zorder=4,s=75)
    fs.label(ax,4.28,467,'原算法取 4 km',10,fs.ink)
    fs.label(ax,1.9,108,'粗图各分区封闭部分',10,fs.rust)
    fs.note(f,.57,.119,'横轴单位为公里。两线均据原分区粗格，未用细图修正。',10,fs.muted)
    fs.note(f,.055,.051,'据 Pinho（2026）、Geoscience Australia 等（2018，CC BY 4.0）及 GMRT 重算。上栏用全图四邻接，粗格面积按细格数量分配。',10,fs.muted)
    fs.save(f,HERE/'gaps')
def scores():
    v=pd.read_csv(HERE/'exponent.csv')
    d=pd.read_csv(HERE/'options.csv')
    q=pd.read_csv(HERE/'detail.csv').query("group=='cell' and u18==u18")
    f=fs.start('74–75','Pinho  /  Zenodo 25167714','同一套数据改变飞法权重，第一名移动 533 公里',
      '左图只改变三种飞法的相对权重。右图只改变 2018 年覆盖的画法。两项变化都有历史资料可查，均不能据此反推出真实失事概率。',8.6)
    fs.note(f,.055,.718,'01    纬度带分数与第一名的变动',13,fs.ink,True)
    ax=fs.axes(f,[.10,.295,.365,.355])
    a=v.query("field=='caption_coarse' and evidence=='smc'")
    for i,(col,lab) in enumerate([(fs.teal,'34–35°S'),(fs.rust,'37–38°S')]):
        ax.plot(a.exponent,100*(a.north if not i else a.south),lw=2.6,color=col)
        fs.label(ax,.975,(6 if not i else 57),lab,11,col,True,ha='right')
    ax.axvline(.187,c=fs.muted,ls='--',lw=1)
    fs.label(ax,.34,39,'首位换区',10,fs.ink,True)
    fs.label(ax,.34,32,'α ≈ 0.187',10,fs.muted)
    ax.set(xlim=(0,1),ylim=(0,70),yticks=[0,20,40,60]);ax.set_yticklabels(['0','20%','40%','60%'])
    fs.note(f,.09,.221,'从原权重逐步引入上游模型的对数证据（α）',10,fs.muted)
    fs.note(f,.055,.155,'线为每个纬度带的相对分数。原十组邻域的总分占比',11,fs.ink)
    fs.note(f,.055,.11,'由 14.35% 降至约 0.91%。',11,fs.ink)
    fs.note(f,.539,.718,'02    七个目标格的 2018 年图上覆盖比例',13,fs.ink,True)
    ax=fs.axes(f,[.58,.295,.348,.355],grid='x')
    y=np.arange(len(q))
    ax.hlines(y,0,q.closed,lw=2,color=fs.fog)
    ax.scatter(q.closed,y,c=fs.rust,s=58);ax.scatter(q.u18,y,c=fs.teal,s=58)
    ax.set(xlim=(-3,103),ylim=(6.6,-.6),xticks=[0,25,50,75,100])
    ax.set_xticklabels(['0','25%','50%','75%','100%'])
    ax.set_yticks(y,[f'T{i:02}' for i in q['rank']])
    fs.note(f,.56,.221,'●  第 18 期周报着色',11,fs.teal,True)
    fs.note(f,.78,.221,'●  闭合折线',11,fs.rust,True)
    fs.note(f,.54,.155,'T05、T09、T10 在可读区以外。只更换覆盖图，',11,fs.ink)
    fs.note(f,.54,.11,'首位从 T01 变为 T02。',11,fs.ink)
    fs.note(f,.055,.045,'依据 Pinho（2026）原输入、MH370-CAPTION 及马来西亚 2018 年周报。排名对照只改变指定变量。',10,fs.muted)
    fs.save(f,HERE/'switch')
if __name__=='__main__':gaps();scores()
