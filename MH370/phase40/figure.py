"""Original computed polar and metric diagrams, without republishing image chips."""
from pathlib import Path
import sys, numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from figstyle import *
def polar(f,box,angle,color):
    ax=f.add_axes(box,projection='polar')
    ax.patch.set_visible(False)
    ax.set_theta_zero_location('N');ax.set_theta_direction(-1)
    ax.grid(lw=.7,color=fog)
    ax.spines['polar'].set_color(fog)
    ax.set_xticks(np.deg2rad(np.arange(0,360,45)),['北','45°','东','135°','南','西南','西','西北'],fontproperties=font(9),color=muted)
    ax.set_yticks([]);ax.set_ylim(0,1.13)
    for an in angle:
        k=np.radians([an,an+180]);ax.plot(k,[.88,.88],lw=1.,alpha=.22,c=color,zorder=2)
    m=np.angle(np.mean(np.exp(2j*np.radians(angle))))/2
    ax.plot([m,m+np.pi],[.98,.98],color=color,lw=3.6,zorder=4)
    for ref in [137,175]:
        h=np.radians(ref);ax.plot([h,h+np.pi],[1.11,1.11],color=ink,ls=(0,(3,4)),lw=1,zorder=3)
    return np.degrees(m)%180
def main():
    z=pd.read_csv(HERE/'axes.csv.gz').query("source=='target' and threshold==.25 and radius==12 and not ui")
    rows=pd.read_csv(HERE/'pairs.csv').query("position=='printed' and k==0 and a==61 and b<=63").sort_values('b')
    f=start('40','2014.03.23    /    光学影像与波向','标记的长轴接近风浪波峰，背景亮纹接近涌浪波峰',
      '左侧两图各有 67 条线，粗线为合成主轴。虚线标出东北图海况模型的两个参考波峰方向。右图检验三个近邻能否落在同一组波峰上。',8.35)
    for i,(x,col,arr,head,tail) in enumerate([(.053,rust,z.axis,'人工标记内的亮区','长轴与当地风浪波峰的平均夹角'),
        (.327,teal,z.sea,'框外海面纹理','亮纹与当地第一组涌浪的平均夹角')]):
        angle=polar(f,[x,.302,.227,.376],arr,col)
        note(f,x+.114,.721,head,13,ink,True,ha='center')
        note(f,x+.114,.243,f'{angle:.1f}°',18,col,True,ha='center')
        note(f,x+.114,.19,tail,10,muted,ha='center')
        e=abs(z.diff0).mean() if not i else abs((z.sea-z.crest1+90)%180-90).mean()
        note(f,x+.114,.152,f'{e:.1f}°',12,ink,True,ha='center')
    ax=axes(f,[.63,.264,.297,.427],None)
    note(f,.777,.721,'东北图 3、4、5 号标记',13,ink,True,ha='center')
    ax.set_aspect('equal');ax.set_xlim(-21,97);ax.set_ylim(-66,35)
    ax.set_xticks([0,40,80]);ax.set_yticks([-40,0,20])
    v=np.radians(85)
    east,north=np.r_[0,rows.e],np.r_[0,rows.n]
    y=np.array([-67,36])
    for h in [0,78]:
        x=(h-y*np.cos(v))/np.sin(v)
        ax.plot(x,y,color=teal,ls=(0,(5,3)),lw=1.5)
    ax.plot(east[[0,1,2,0]],north[[0,1,2,0]],color=muted,lw=1)
    ax.scatter(east,north,s=56,color=rust,zorder=5)
    for i,(x,y0) in enumerate(zip(east,north)):
        label(ax,x-8,y0+(-2 if i==2 else 3),str(3+i),12,rust,True)
    for x,y0,s in [(31,9,'67.0 m'),(6,-23,'67.1 m'),(65,-21,'49.6 m')]:label(ax,x,y0,s,10,ink)
    ax.annotate('',xy=(82,-54),xytext=(5,-54),arrowprops=dict(arrowstyle='<->',color=teal))
    label(ax,44,-51,'78 m',10,teal,True,ha='center')
    note(f,.78,.19,'东向与北向距离，单位为米',10,muted,ha='center')
    note(f,.78,.152,'固定 78 米波长时，最小相位跨度 15.7 米',11,ink,True,ha='center')
    note(f,.056,.068,'来源为 GA 2017/13 附录与 CAWCR 逐时再分析。本图省去叠有光标线的三幅截图。朝向会受海况、姿态、成像和人工筛选共同影响。',10,muted)
    save(f,HERE/'orientations')
if __name__=='__main__':main()
