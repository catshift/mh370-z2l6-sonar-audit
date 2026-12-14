from selection_null import *
from scipy.stats import binomtest
from figstyle import *
def readings():
    rows=[]
    for p in sorted(ROOT.glob('null_*.csv.gz')):
        a=pd.read_csv(p)
        sc,kind=p.name.split('.')[0].split('_')[1:]
        n=a.id.max()
        assert len(a)==(n+1)*6 and a.flag.max()==0 and a.groupby('id').rule.nunique().min()==6
        assert abs(a[a.rule=='base'].improvement).max()==0.
        w=a[a.rule=='base'].set_index('id').score
        assert np.max(abs(a.id.map(w)-a.score-a.improvement))<1e-6
        for key,c in [('fixed',a[a.rule=='angle1']),('five',a.sort_values('score').drop_duplicates('id'))]:
            obs=c[c.id==0].improvement.iloc[0]
            z=c[c.id>0]
            num=int((z.improvement>=obs).sum())
            g=binomtest(num,n).proportion_ci(.95,method='wilson')
            rows.append(dict(scenario=sc,error=kind,rule=key,n=n,observed=obs,number=num,fraction=num/n,
                approx_lower=g.low,approx_upper=g.high,bound=z.bound.mean(),upper_speed=((z.mach-.85).abs()<.0001).mean(),
                latest=((z.tm-2330.).abs()<.01).mean(),min_south=z.south.min(),max_south=z.south.max()))
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'null_summary.csv',index=False,float_format='%.7f')
    return q
def audits():
    a=pd.read_csv(ROOT/'predict_full.csv.gz')
    b=pd.read_csv(ROOT/'predict_selection.csv')
    assert len(a)==5*9*16*5 and len(b)==5*9*12
    assert a.flag.max()==0
    for key,v in b.iterrows():
        d=a[(a.hold==v.hold)&(a.scenario==v.scenario)]
        if v.convention=='geodesic':d=d[d['mode']=='geodesic']
        if v.selection=='angle1':d=d[d.rule=='angle1']
        elif v.selection!='chosen':d=d[d.family==v.selection]
        assert abs(v.score-d.score.min())<1.e-5
    return b
def plot(b,t):
    f=start('08   /   改向与留出检验','内部交叉检验     •     未用燃油筛选',
       '改向模型预测得更准，但噪声本身也能带来改善',
       '每次留出一整组通信数据。左图只看没有参加拟合的残差，右图假定实际沿大圆飞行，再从五个时刻择优。',9.25)
    a=axes(f,[.089,.255,.438,.398],'y')
    c=axes(f,[.70,.255,.229,.398],'x')
    q=b[(b.convention=='all')&(b.scenario=='shift')&(b.hold!='none')]
    ids=['C1','1941','2041','2141','2241','2314','0011','0019']
    for j,(key,color,label_) in enumerate([('base',muted,'无改向'),('speed',amber,'仅变速'),('angle',teal,'仅改向'),('both',blue,'改向并变速')]):
        y=q[q.selection==key].set_index('hold').loc[ids]
        a.bar(np.arange(8)+(j-1.5)*.205,np.sqrt(y.loss2),width=.19,color=color)
        note(f,.071+j*.118,.165,'■  '+label_,10,color,True)
    a.set(xlim=(-.6,7.6),xticks=np.arange(8),ylim=(0,4.05),yticks=[0,1,2,3,4])
    a.set_xticklabels(['18:39','19:41','20:41','21:41','22:41','23:14','00:11','00:19'],fontsize=9.5)
    z=t[(t.scenario=='shift')&(t.rule=='five')].set_index('error').loc[['compact','common','unit','drift','heavy','wider']]
    y=np.arange(6)[::-1]
    cs=[blue,muted,teal,muted,muted,rust]
    c.hlines(y,100*z.approx_lower,100*z.approx_upper,color=cs,lw=2.5)
    c.scatter(100*z.fraction,y,s=39,c=cs,zorder=3)
    c.set(xlim=(-.25,16.25),ylim=(-.55,5.55),yticks=y,xticks=[0,4,8,12,16])
    c.set_yticklabels(['时延 × 0.7','频偏有共同偏差','基线误差','频偏连续漂移','厚尾误差','时延 × 1.3'],fontproperties=font(10))
    for (i,r),yy,col in zip(z.iterrows(),y,cs):
        label(c,r.approx_upper*100+.33,yy,f'{100*r.fraction:.1f}%',10,col,True,va='center')
    note(f,.073,.73,'01     留出组的归一化残差长度，越短越好',12,ink,True)
    note(f,.579,.73,'02     随机改善至少达到实测水平的比例',12,ink,True)
    note(f,.59,.17,'线段为模拟次数带来的 95% 区间，不含模型误差。',10,muted)
    note(f,.071,.09,'左图按每组可用的测距、频偏分别标准化后求向量长度。右图限定大圆及早段绕行，未穷尽所有试选过程。',10,muted)
    note(f,.071,.05,'同一批观测反复使用。数字只用于检验模型，不给出曾经改向的概率。',10,muted)
    save(f,ROOT/'selection')
if __name__=='__main__':
    t=readings()
    print(t[['scenario','error','rule','fraction','bound']].round(3).to_string(index=False))
    plot(audits(),t)
