"""Why a close fit to a selected spot is weak evidence."""
from pathlib import Path
import sys,numpy as np,pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
from figstyle import *
def figure():
    all=pd.read_csv(D/'nearest.csv.gz')
    loc=all.query("hold=='last' and cap==10 and end==1")
    b=loc.query("km==0").pivot(index='id',columns='subset',values='dist')
    refs=pd.read_csv(D/'repeat_near.csv.gz').query("version=='main' and km>0 and subset=='broad'")
    ctr=loc.query("km>0 and subset=='broad'")
    a=pd.concat([refs[['id','km_to_end']],ctr[['id','dist']].rename(columns={'dist':'km_to_end'})])
    f=start('17   /   位置检验','未用末次时延训练    •    5,187 条轨迹    •    822,300 组海面延续',
      '最近的模拟点能离得很近，周围的对照也能',
      '每个位置取与模拟点的最短距离。去掉下降减慢的假设，有些位置相差十多公里。附近 32 个平移点用于检验近距离是否罕见。',8.5)
    ids=['B0006','B0010','B0070','B0025','B0086','B0106','B0011','weekB']
    y=np.arange(len(ids))[::-1]
    ax=axes(f,[.126,.215,.42,.47],grid='x')
    ax.set_yticks(y,ids)
    ax.set_xticks([0,5,10,15,20,25,30])
    ax.set_xlim(-.6,30.5)
    ax.set_ylim(-.7,7.7)
    ax.tick_params(axis='y',colors=ink)
    note(f,.08,.735,'示例到核验中心的距离   /   km',14,ink,True)
    for id,j in zip(ids,y):
        r=b.loc[id];u,v=r.broad,r.fast
        ax.plot([u,v],[j,j],color='#8ba7ac',lw=2.3,zorder=1)
        ax.scatter([v],[j],color=rust,s=65,marker='D',zorder=2)
        ax.scatter([u],[j],color=teal,s=39,zorder=3)
        label(ax,u+.78,j,f'{u:.2f}',11,ink,False,va='center',bbox=dict(facecolor=bg,edgecolor='none',pad=.9))
        if v-u>2.:label(ax,v+.78,j,f'{v:.2f}',11,rust,True,va='center')
    ax2=axes(f,[.627,.215,.252,.47],grid='x')
    ax2.set_ylim(ax.get_ylim());ax2.set_xlim(0,32);ax2.set_xticks([0,8,16,24,32]);ax2.set_yticks([])
    note(f,.626,.735,'对照点也在 1 km 内   /   个',14,ink,True)
    for i,j in zip(ids,y):
        vals=a[a.id==i].km_to_end
        assert len(vals)==32
        n=(vals<=1.).sum()
        ax2.barh(j,32,color='#e3ebeb',height=.4)
        ax2.barh(j,n,color=teal,height=.4)
        label(ax2,33.1,j,f'{n} / 32',11,ink,True,va='center')
    note(f,.079,.121,'●',13,teal,True);note(f,.10,.121,'全部延续',11,ink)
    note(f,.199,.121,'◆',13,rust,True);note(f,.22,.121,'去掉下降减慢。两者相同则标一次。',11,ink)
    note(f,.57,.121,'平移 5 或 10 km，各取 16 个等间隔方位。',11,muted)
    note(f,.079,.055,'weekB 是 2018 年周报图痕的对齐位置。各行均使用相同观测，事后挑选最近值。数字不表示飞机位置的测量精度。',11,muted)
    save(f,D/'distance')
def selection():
    t=pd.read_csv(D/'translation.csv')
    a=pd.read_csv(D/'limits.csv').query("variant=='terrain'").set_index('group')
    f=start('17   /   空白与提案框','主配准    •    2024 年东南提案轮廓',
      '为什么有一条窄带，看起来刚好贴着提案框？',
      '把旧图覆盖的地方逐步去掉，剩下的模拟点更多地集中在边缘。再沿弧平移这些点，落进同一提案框的数量还会增加。',8.35)
    ax=axes(f,[.18,.246,.27,.41],grid='x')
    ax.set_xticks([0,20,40,60],['0','20%','40%','60%'])
    ax.set_xlim(0,60);ax.set_ylim(-.6,4.6)
    tags=['all','empty','no18','residual','stable']
    names=['起始样例','四图缺像素','再扣周报描图','再扣旧边界与余量','四向平移也保留']
    ax.set_yticks(range(4,-1,-1),names,fontproperties=font(11))
    note(f,.069,.725,'各步剩余例子中，位于东南框内的比例',13,ink,True)
    for j,k in zip(range(4,-1,-1),tags):
        r=a.loc[k]
        ax.barh(j,100*r.share,color=teal if k!='stable' else rust,height=.44)
        label(ax,100*r.share+1,j,f'{100*r.share:.2f}%',10.5,ink,True,va='center')
    ax=axes(f,[.588,.246,.347,.41],grid='y')
    b=t.query("direction=='along'").sort_values('km')
    ax.plot(b.km,b.inside,color=teal,lw=2.)
    ax.set_xlim(-200,200);ax.set_xticks(np.arange(-200,201,100));ax.set_ylim(0,910);ax.set_yticks(np.arange(0,901,200))
    note(f,.561,.725,'沿弧平移后落入框内的个数   /   共 1,185 组',13,ink,True)
    for x in [-100,0]:
        y=int(b.loc[b.km==x,'inside'].item())
        ax.scatter([x],[y],color=rust,s=50,zorder=3)
        label(ax,x,y+57,str(y),11,rust,True,ha='center')
    note(f,.76,.156,'平移距离 / km     正值向东北',10.8,muted,False,ha='center')
    note(f,.071,.148,'原始 822,300 组中有 1,422 组在框内。',11,muted)
    note(f,.071,.066,'旧边界外扩 2 km。平移试验保持原始入选集合不变，没有重新检查计时和图像空白。该对照只衡量与提案框的几何重合。',11,muted)
    save(f,D/'selection')
if __name__=='__main__':figure();selection()
