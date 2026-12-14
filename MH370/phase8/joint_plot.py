from early_tracks import *
from figstyle import *
import matplotlib.ticker as mt
def make():
    a=pd.read_csv(ROOT/'early_tracks.csv.gz')
    q=pd.read_csv(ROOT/'early_best.csv').set_index('case')
    d=pd.read_csv(ROOT/'through.csv')
    f=start('08   /   北段接续与整段电话','全部时间为 UTC     •     预测与观测分列',
        '一次电话能约束大转弯的时间，却仍容许不同路线',
        '把同一批候选路线从 18:02 向前重放。电话期间的变化量可以检验转弯时刻，不能单独测出飞机的位置。',9.3)
    u=axes(f,[.075,.247,.453,.438],'both');v=axes(f,[.606,.445,.332,.235],'both')
    tags=[('base_ramp','早转，直接',muted, '-.'),('shift_ramp','早转，绕行',blue,'-'),('shift_adjust_ramp','早转，绕行并后续改向',teal,'-'),('late_mix_adjust_ramp','晚转，下降及多次调整',rust,'--')]
    for j,(key,label_,color,linestyle) in enumerate(tags):
        path=a[(a.case==key)&a.seconds.between(1332,2456.355)]
        z=path[path.seconds.between(2395.35,2456.355)]
        u.plot(path.lon,path.lat,color=color,lw=2.,ls=linestyle,zorder=5-j*.1)
        u.plot(z.lon,z.lat,color=color,lw=5.,zorder=6)
        u.scatter(*path[['lon','lat']].iloc[0],s=29,c=color,zorder=5)
        x=.068+(j//2)*.22;y=.169-(j%2)*.047
        note(f,x,y,'━  '+label_,10,color,True)
    u.set(xlim=(94.12,96.71),ylim=(6.,7.75),xticks=np.arange(94.5,96.71,.5),yticks=np.arange(6.,7.8,.5))
    u.xaxis.set_major_formatter(mt.StrMethodFormatter('{x:g}°E'))
    u.yaxis.set_major_formatter(mt.StrMethodFormatter('{x:g}°N'))
    u.scatter(*REF['GA_line'],c=ink,marker='x',s=55,zorder=7)
    label(u,95.98,6.36,'GA 末点',10,ink,True)
    label(u,94.22,7.649,'通话中',10,rust,True)
    label(u,95.22,7.57,'向西北飞行',10,blue)
    u.annotate('',xy=(95.83,7.12),xytext=(96.08,6.92),arrowprops=dict(arrowstyle='->',lw=1.4,color=ink))
    u.annotate('',xy=(96.311,6.59),xytext=(96.18,6.46),arrowprops=dict(arrowstyle='-',lw=.8,color=muted))
    # BFO span diagnostic; same duration and midpoint may have three different flight models.
    v.axhline(4.,color=ink,ls='--',lw=1.2)
    for j,(k,col) in enumerate([(100,blue),(130,teal),(175,rust)]):
        w=d[d.duration==k]
        v.scatter(w.seconds,w.range_c1,c=col,s=17,alpha=.82)
        note(f,.601+j*.116,.37,f'●  {k} 秒',10,col,True)
    v.set(xlim=(2300,2555),ylim=(-1.5,47),xticks=[2340,2400,2460,2520],yticks=[4,15,30,45])
    v.xaxis.set_major_formatter(mt.FuncFormatter(lambda x,i:utc(x)[:5]))
    note(f,.075,.733,'01     18:22 起的局部路线   /   加粗段为通话期间',12,ink,True)
    note(f,.593,.733,'02     转弯中点与预测频偏跨度（Hz）',12,ink,True)
    note(f,.60,.309,'虚线为 51 条记录的实际跨度 4 Hz',11,ink,True)
    note(f,.60,.222,'若把 61 秒通话全部放在转弯内，78 组平飞\n示例最小跨度为 9.81 Hz。若转弯在第一条\n记录前已基本完成，模型可给出很小的变化。',10.6,muted,linespacing=1.7)
    note(f,.067,.055,'按测距与频偏拟合的条件航迹。若同步改变高度、改变转弯速率或频偏出现系统漂移，上述检验会改变。未使用声呐与残片拟合。',10,muted)
    save(f,ROOT/'turn')
if __name__=='__main__':make()
