"""Only the measured raster cells and control counts saved in the repository."""
import numpy as np,pandas as pd,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
import figstyle as fs
def plot():
    t=pd.read_csv(HERE/'cutout.csv.gz')
    m=t.pivot(index='row',columns='col',values='rad')
    d=pd.read_csv(ROOT/'phase22'/'validation.csv').query("group=='pooled_all' and min_cover==.8 and quality=='dark'")
    f=fs.start('18–22','Suomi NPP    /    2014-03-07 18:55 UTC','夜光图里有亮点，身份仍然不明',
         '两个最亮格复制了同一列的同一读数。把 294 条已有航迹投到其他夜晚，1 公里范围内也会遇到同样突出的光源。',8.65)
    fs.note(f,.055,.722,'单轨重投影图    /    约 13 × 13 km',12,fs.ink,True)
    ax=f.add_axes([.04,.201,.345,.47])
    ax.imshow(m.to_numpy(),cmap='magma',vmin=-.1,vmax=.75,interpolation='nearest')
    ax.axis('off')
    j=1831-m.index.min();i=3151-m.columns.min()
    for shift,v,color,offset in [(0.5,'0.749','#ffffff',-4),(2.,'0.300','#ffffff',5)]:
        ax.annotate(v,xy=(i+.5,j+shift),xytext=(i+4,j+shift+offset),fontsize=11,fontweight='bold',color=color,arrowprops=dict(color=color,arrowstyle='-',lw=.9))
    ax.plot([1.,5.33],[26.6]*2,lw=2,c='white')
    fs.label(ax,1.,26.,'2 km',9,'white')
    fs.note(f,.44,.722,'对照夜中，至少出现一个同等级光源的比例',12,fs.ink,True)
    ax=fs.axes(f,[.46,.265,.47,.36])
    for zone,col,dx in [('disk',fs.blue,-.16),('last_any_6',fs.teal,.16)]:
        z=d[(d.zone==zone)&(d.km<=22)].sort_values('km')
        x=np.arange(len(z))+dx
        ax.bar(x,100*z.strong/z.n,color=col,width=.29)
        for u,i,n in zip(x,z.strong,z.n):
            fs.label(ax,u,100*i/n+1.1,f'{int(i)}/{int(n)}',9,col,True,ha='center')
    ax.set(ylim=(0,36),yticks=[0,10,20,30],xticks=range(5))
    ax.set_yticklabels(['0','10%','20%','30%']);ax.set_xticklabels(['1 km','2 km','5 km','10 km','22 km'])
    fs.note(f,.46,.20,'■  原位单圆',11,fs.blue,True)
    fs.note(f,.69,.20,'■  294 条航迹投影的圆并集',11,fs.teal,True)
    fs.note(f,.055,.125,'单位为 nW/(cm²·sr)。右图要求至少八成海面符合暗夜与质量规则，允许云。峰值、超背景及稳健信噪比均达到事件水平。',10,fs.ink)
    fs.note(f,.055,.067,'资料来自 World Bank Light Every Night。图中比例用于说明搜索范围的影响，不能换算成亮点来自 MH370 的概率。',10,fs.muted)
    fs.save(f,HERE/'light')
if __name__=='__main__':plot()
