"""Changing a single physical time versus reselecting a model in the d holdout."""
from rolling_plot import *
def minute(d):return (d//100-21)*60+d%100
def draw():
    d=pd.read_csv(ROOT/'paired_forward.csv').query('step==10')
    v=pd.read_csv(ROOT/'local_selection.csv')
    v=v[(v.method=='fine')&(v.hold=='d')&v.choice.str.isnumeric()&(v.family=='both1')&(v.stamp.between(2050,2120))]
    f=start('08   /   改向时刻','UTC     •     扣下 00:11 与 00:19     •     34°–36.5°S',
      '只移改向时刻，解释不了两条路线的差距',
      '两条路线在 23:14 以前及当时的记录上几乎同分。取 19:41 各自状态向前重放，固定控制量，仅改变一次改向变速的时间。',8.2)
    ax=axes(f,[.085,.25,.57,.436])
    note(f,.084,.736,'末次时延误差   /   微秒，预测减观测',13,ink,True)
    for k,col in [(2050,rust),(2110,teal)]:
        a=d[d.anchor==k]
        ax.plot(minute(a.trial),a.delay_0019,c=col,lw=2.9)
    ax.scatter(minute(v.stamp),v.delay_0019,facecolor=ink,edgecolor=bg,lw=1.6,zorder=4,s=65)
    ax.axhline(0,color=muted,lw=.8)
    ax.set_xticks(np.arange(-10,21,5),['20:50','20:55','21:00','21:05','21:10','21:15','21:20'])
    ax.set_yticks(np.arange(-100,701,100))
    ax.set(xlim=(-11,21),ylim=(-135,748))
    note(f,.705,.728,'相同留出规则，独立拟合',13,ink,True)
    for j,t in enumerate([2050,2110]):
        a=v[v.stamp==t].iloc[0]
        y=.633-j*.222
        col=rust if j==0 else teal
        note(f,.705,y,'20:50   真航向   FL390' if j==0 else '21:10   真航迹   FL320',13,col,True)
        note(f,.705,y-.066,f'训练分  {a.score:.4f}      南纬  {a.south:g}°',11,muted)
        note(f,.705,y-.13,f'{a.delay_0019:+.1f} 微秒',16,col,True)
    note(f,.085,.117,'●  各时刻放开所有选项后重选',11.5,ink,True)
    note(f,.383,.117,'━━   沿 20:50 解重放',11.5,rust,True)
    note(f,.638,.117,'━━   沿 21:10 解重放',11.5,teal,True)
    note(f,.085,.048,'圆点仅表示各时刻按保留资料选出的解。它们可以来自不同航法和高度。预报失败检验模型，不能确认是否真的改过向。',10.5,muted)
    save(f,ROOT/'local')
if __name__=='__main__':draw()
