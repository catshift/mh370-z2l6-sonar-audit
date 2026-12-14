"""Summaries of the outboard flap route checks. No Bayesian probabilities."""
from flap_tables import *
from figstyle import *
from matplotlib.ticker import PercentFormatter
def plot():
    a=pd.read_csv(HOME/'flap_per_million.csv').query('drift=="primary" and grid=="all"')
    p=pd.read_csv(HOME/'flap_pairs.csv').query('band=="all" and drift=="seven" and event=="wet25_1"')
    z=pd.read_csv(HOME/'flap_separation.csv').query('drift=="seven" and scenario=="fine"')
    f=start('05   /   外侧襟翼','2014.03 – 2016.06    ·    印度洋漂流','找到相似的到达数量，未必能找回同一条路径',
           '上排为每百万次投放中的触岸次数。下排从相同位置重放同一批物体，只在最后 61 天改用较密的海流与风浪格点。',11.)
    for i,(col,xx,mx,ttl) in enumerate([('pemba_coast25_',.074,870,'奔巴岛周围 25 km 首次触岸'),('bernache_coast25_',.541,13500,'毛里求斯小岛周围 25 km 首次触岸')]):
        note(f,xx,.744,ttl,13,ink,True)
        ax=axes(f,[xx,.530,.393,.169])
        ax.set_ylim(0,mx);ax.set_xlim(-.53,2.53)
        ax.tick_params(axis='y',labelsize=9)
        for j,k in enumerate(['0','90']):
            val=a[col+k].to_numpy()
            x=np.arange(3)+(-.185 if j==0 else .185)
            ax.bar(x,val,width=.345,color=[blue,aqua][j],edgecolor='none')
            for u,v in zip(x,val):label(ax,u,v+.035*mx,f'{v:,.0f}',10,ink,True,ha='center')
        ax.set_xticks(np.arange(3),[a.replace('-','–')+'°S' for a in BANDS])
    note(f,.074,.448,'蓝色为整个漂流期至发现日，绿色只取最后 90 天。两图纵轴不同。三种主要假设共 600 万次，三个纬度组分别 210、180、210 万次。',10,muted)
    note(f,.074,.380,'发现日仍漂在参考点 25 km 内的路径',13,ink,True)
    note(f,.074,.343,'七种假设合计，按投放编号和漂移规律逐一比对',10,muted)
    for j,txt in enumerate(['附近岛屿','原网格','加密后','两次都在']):
        note(f,[.074,.240,.322,.410][j],.290,txt,10,muted,True)
    for i,(tag,name) in enumerate([('kojani','科贾尼'),('bernache','伯纳什')]):
        q=p[(p.site==tag)&(p.scenario=='fine')].iloc[0]
        for j,txt in enumerate([name,str(int(q.original)),str(int(q.updated)),str(int(q.both))]):
            note(f,[.074,.240,.322,.410][j],.237-i*.056,txt,13,rust if j==3 else ink,True)
    note(f,.54,.380,'两条路径相距不到 25 km 的比例',13,ink,True)
    ax=axes(f,[.566,.158,.357,.185])
    for tag,name,col in [('kojani','科贾尼',teal),('bernache','伯纳什',rust)]:
        u=z[z.site==tag].sort_values('days')
        ax.plot(u.days,u.under25km,'o-',color=col,lw=2,ms=5)
    ax.set_xticks([1,7,14,30,60]);ax.set_yticks([0,.5,1.])
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlim(-1,62);ax.set_ylim(0.,1.025)
    label(ax,45,.68,'科贾尼',10,teal,True)
    label(ax,45,.52,'伯纳什',10,rust,True)
    ax.tick_params(labelsize=9)
    note(f,.926,.116,'加密后天数',9,muted,False,ha='right')
    note(f,.074,.084,'折线分母只含两个网格都仍在水中的路径，会随天数减少。科贾尼是奔巴岛附近的补充地名线索。时间、漂浮状态和精确拾获点均有不确定性。',9.5,muted)
    note(f,.074,.049,'资料来自 BRAN2020、CAWCR、GSHHG 及马来西亚交通部残骸表。网格差异反映模型敏感性，不能直接推算坠机概率。',9.5,muted)
    save(f,HOME/'two_flaps')
if __name__=='__main__':plot()
