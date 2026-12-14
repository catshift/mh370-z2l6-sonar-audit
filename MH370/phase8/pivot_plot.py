"""Check dense schedule results and make a paired, matched-control figure."""
from pivot_scan import *
from figstyle import *
def main():
    def load(name):return pd.read_csv(ROOT/name,dtype={'hold':str})
    f=load('pivot_all.csv.gz')
    v=load('pivot_controls.csv')
    a=load('pivot_expanded.csv.gz')
    old=load('pivot_best.csv')
    primary=v[(v.law=='any')&(v.constraint=='any')].copy()
    assert len(f)==11790 and (f.flag==0).all() and f.groupby(['hold','family','mode'])['pivot'].nunique().eq(131).all()
    assert len(primary)==54 and primary.groupby(['schedule','family']).size().eq(9).all()
    for (hold,family),q in a.groupby(['hold','family']):
        assert set(q.loc[q.coarse,'pivot'])==set(design('shift',hold,family+str(i)).n.c.pivot for i in range(5))
        u=f[(f.hold==hold)&(f.family==family)]
        assert set(u.sort_values('score').drop_duplicates('pivot')['pivot'][:6]).issubset(q['pivot'])
        for k,t in u.groupby('mode'):assert set(t.nsmallest(2,'score')['pivot']).issubset(q['pivot'])
    b=primary[primary.schedule=='dense'].merge(old,on=['family','hold','mode','pivot'],validate='1:1')
    assert len(b)==18 and abs(b.loss_x-b.loss_y).max()<.00001
    assert np.allclose(a.loss,(a.bt.fillna(0)/np.where(a.hold=='0019',62,29))**2+(a.bf.fillna(0)/7)**2,atol=.00001)
    assert primary.loc[primary.hold=='none','loss'].eq(0).all()
    p0=primary[(primary.schedule=='five')&(primary.hold!='none')].set_index(['family','hold'])
    p1=primary[(primary.schedule=='dense')&(primary.hold!='none')].set_index(['family','hold'])
    q=pd.DataFrame(dict(score_5=p0.score,score_dense=p1.score,t_5=p0.utc_pivot,t_dense=p1.utc_pivot,
        mode_5=p0['mode'],mode_dense=p1['mode'],loss_5=p0.loss,loss_dense=p1.loss,increase=p1.loss-p0.loss))
    q.to_csv(ROOT/'pivot_difference.csv',float_format='%.7f')
    out=[]
    for (hold,family),p in f.groupby(['hold','family']):
        for delta in [.025,.1,.25,.5,1.,2.,4.]:
            d=p[p.score<=p.score.min()+delta]
            out.append(dict(hold=hold,family=family,delta=delta,modes=d['mode'].nunique(),rows=len(d),
               unique=d['pivot'].nunique(),first=utc(d['pivot'].min()),last=utc(d['pivot'].max()),
               north=d.south.min(),south=d.south.max(),boundary=d.boundary.sum()))
    pd.DataFrame(out).to_csv(ROOT/'pivot_width.csv',index=False,float_format='%.6f')
    fig=start('08G','卫星通信   /   分组留出','时刻选得更细，留出记录的误差反而变大',
            '左图采用全部记录，每个时刻保留五种导航方式中分数最低的一条。右图逐次扣掉一整组，在剩余数据上重新选择。')
    note(fig,.055,.724,'各改向时刻与最低分的差距',14,ink,True)
    note(fig,.576,.724,'留出误差变化   ·   同时允许变速',14,ink,True)
    ax=axes(fig,[.072,.224,.433,.43])
    for family,c,txt in [('angle',teal,'只改向'),('both',rust,'改向和变速')]:
        u=f[(f.hold=='none')&(f.family==family)].groupby('pivot').score.min().sort_index()
        t=(u.index-10800.)/60
        ax.plot(t,u-u.min(),lw=2,color=c,label=txt,zorder=4)
        ax.scatter((u.idxmin()-10800)/60,0,color=c,edgecolor='white',s=45,zorder=5)
    ax.axhspan(0.,1.,color=fog,alpha=.5)
    ax.set_xlim(-48,162);ax.set_xticks([-45,0,45,90,135],['20:15','21:00','21:45','22:30','23:15'])
    ax.set_yticks(np.arange(0,8,2));ax.set_ylim(-.25,6.5)
    ax.legend(loc='upper right',prop=font(10),frameon=False)
    note(fig,.074,.166,'UTC    ·    截取 20:12 至 23:42，分数差越小越好',10,muted)
    ax=axes(fig,[.634,.224,.294,.43],'x')
    u=q.loc['both'].loc[HOLDS[1:]].increase
    bars=ax.barh(np.arange(len(u)),u,color=np.where(u.values<0,teal,rust),height=.53)
    ax.set_yticks(np.arange(len(u)),['18:39','19:41','20:41','21:41','22:41','23:14','00:11','00:19'])
    ax.set_xlim(-1.1,5.65);ax.set_xticks([0,2,4]);ax.axvline(0,color=ink,lw=.8);ax.invert_yaxis()
    for j,n in enumerate(u):
        label(ax,n+.12 if n>=0 else n-.12,j,f'{n:+.2f}',10,ink,ha='left' if n>=0 else 'right',va='center')
    note(fig,.576,.166,'131 个候选时刻的误差减去 5 个时刻的误差，正数为恶化',10,muted)
    note(fig,.055,.092,'扣掉 19:41 后，密集扫描改选 23:29 的磁航迹。训练分仅改善 0.07，单组预测误差却增加 4.52。',12,ink,True)
    note(fig,.055,.045,'时刻均为模型试探值。相邻时刻共享数据，曲线的最低点不能证明飞机在那里转弯。',10,muted)
    save(fig,ROOT/'pivot')
    print(len(a),len(f),q.groupby(level=0).sum(numeric_only=True)[['loss_5','loss_dense','increase']])
if __name__=='__main__':main()
