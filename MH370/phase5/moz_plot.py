"""Compare time windows within fixed launch bands, scaling to a common denominator."""
from moz_stats import *
from figstyle import *
def figure():
    q=pd.read_csv(HOME/'moz_stability.csv',dtype={'variant':str})
    a=pd.read_csv(HOME/'moz_bands.csv',dtype={'variant':str}).query("band!='all'")
    f=start('05   /   莫桑比克','2015.12 与 2016.02    ·    两件高度可信残片','发现日期怎样改变出发纬度的排序？',
          '每百万次投放中首次在参考点 25 km 内触岸的次数。每个整数纬度测试 12 种漂流假设，共 1,800 万次。横向比较时请留意纵轴。',10.5)
    for j,(site,title) in enumerate([('daghatane','2 号    右翼整流罩附近海岸'),('paluma','3 号    右水平尾翼残片附近海岸')]):
        w=a[a.site==site].groupby('band').sum(numeric_only=True)
        b=q[(q.site==site)&(q.band!='all')&(q.forcing=='fine')&(q.metric=='25_30')&(q['variant']=='all')].set_index('band').sort_index()
        x=.081+j*.464
        note(f,x,.733,title,13,ink,True)
        ax=axes(f,[x,.525,.386,.165])
        v=w.land/w.n*1e6
        ax.bar(np.arange(3),v,color=blue,width=.56)
        ax.set_ylim(0,705)
        ax.set_xticks(np.arange(3),[i.replace('-','–')+'°S' for i in w.index])
        for k,y in enumerate(v):label(ax,k,y+20,f'{y:.1f}',11,ink,True,ha='center')
        ax=axes(f,[x,.202,.386,.161])
        for s,col in enumerate([teal,amber]):
            v=b['original' if s==0 else 'modified']/w.n*1e6
            off=(s-.5)*.37
            ax.bar(np.arange(3)+off,v,color=col,width=.34)
            for k,y in enumerate(v):label(ax,k+off,y+2.2,f'{y:.1f}',10,ink,True,ha='center')
        ax.set_xticks(np.arange(3),[i.replace('-','–')+'°S' for i in w.index])
        ax.set_ylim(0,82)
    note(f,.081,.441,'上排允许在发现日以前任意时间抵达。下排只看最后 30 天，绿色沿用原始格点，橙色在最后 61 天换成更密的格点。',11,muted)
    note(f,.055,.102,'第一处的北段与中段频次差距缩小，第二处两组顺序反转。两种格点下都在最后 30 天符合的分别只有 2 条与 41 条。',11,ink,True)
    note(f,.055,.053,'圆心取自 Xai-Xai 与 Vilankulo 的地名。未知早到后滞留的时长、部件受风系数与海岸发现率。模拟频次不能直接换算成失事概率。',10,muted)
    save(f,HOME/'mozambique')
if __name__=='__main__':figure()
