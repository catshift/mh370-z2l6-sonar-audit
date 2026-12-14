"""Validate high-altitude cruise tables and compare conditional minima."""
from cruise_check import *
from figstyle import *
def main():
    a=pd.read_csv(ROOT/'cruise_best.csv').merge(pd.read_csv(ROOT/'cruise_replay.csv')[
         ['case','same_budget','score_dense','error','horizontal_max','extrapolate','gap_dense']],on='case',validate='1:1')
    b=pd.read_csv(ROOT/'fixed_best.csv')
    c=pd.read_csv(ROOT/'latitude_replay.csv')
    u=pd.read_csv(ROOT/'latitude.csv.gz')
    assert len(a)==301 and len(b)==196 and len(u)==24840 and len(c)==414
    assert a.flag.eq(0).all() and b.flag.eq(0).all() and c.flag.eq(0).all()
    assert a.horizontal_max.max()<25 and b.horizontal_max.max()<25 and c.horizontal_max.max()<39
    assert np.allclose(a.score_dense,a.fit+np.where(a.fuel>0,(a.same_budget/np.maximum(a.fuel,1))**2+(a.gap_dense/.01)**2,0),atol=1.e-5)
    assert np.allclose(c.score_dense,c.fit+(c.standard/15.)**2+(c.gap_dense/.01)**2,atol=1.e-5)
    assert np.allclose(c.sort_values('case').score,u.loc[c.sort_values('case')['case']].score)
    d=u[(u.flag==0)&(u.test=='normal')].groupby(['family','slow','south']).score.min()
    assert np.allclose(c.set_index(['family','slow','south']).score.sort_index(),d)
    f=b.query("tag=='L400' and family=='angle1' and fuel==15 and slow==.035").sort_values('mach')
    assert f.extrapolate.max()==0
    p=a.query("test=='normal' and slow in [0,.035] and family in ['base','angle1','both1'] and fuel in [0,15]")
    assert len(p)==192
    rows=[]
    for k,g in c.groupby(['family','slow']):
        j=g.loc[g.score_dense.idxmin()]
        for slack in [0.,1.,2.,4.]:
            q=g[g.score_dense<=j.score_dense+slack]
            rows.append(dict(family=k[0],slow=k[1],delta=slack,ref=j.score_dense,tag=j.tag,mode=j['mode'],
               n=len(q),north=q.south.min(),south=q.south.max(),boundary=q.boundary.sum(),outside=(q.outside>0).sum()))
    pd.DataFrame(rows).to_csv(ROOT/'latitude_width.csv',index=False,float_format='%.6f')
    report=[]
    for keys,g in p.groupby(['family','slow','fuel']):
        r=g.loc[g.score_dense.idxmin()]
        report.append(dict(family=keys[0],slow=keys[1],fuel=keys[2],n=len(g),north=g.south.min(),south=g.south.max(),
             min_min=g.same_budget.min(),max_min=g.same_budget.max(),winner=r['case'],score=r.score_dense,
             boundary=g.boundary.sum(),outside=(g.extrapolate>0).sum()))
    pd.DataFrame(report).to_csv(ROOT/'cruise_summary.csv',index=False,float_format='%.7f')
    fig=start('08H','航迹   /   续航约束','得分相近的航迹，终点相隔数百公里',
              '每隔 0.25° 固定纬度，重新拟合经度、速度、导航方式和早段航迹。全图使用相同的卫星尺度与 15 等效分钟的油耗尺度。')
    note(fig,.055,.724,'每个纬度的最低综合分',14,ink,True)
    note(fig,.613,.724,'固定减速量时的速度试验',14,ink,True)
    ax=axes(fig,[.082,.237,.445,.413])
    for k,hue,txt in [('base',muted,'无额外改向'),('angle1',teal,'只改向一次'),('both1',rust,'改向且可变速')]:
        z=c[c.family==k]
        for slow in [0.,.035]:
            m=z[z.slow==slow].sort_values('south')
            ax.plot(m.south,m.score_dense,lw=2,ls='--' if slow else '-',color=hue,label=txt if not slow else None)
    ax.set_xlim(31.,40.);ax.set_ylim(3,21);ax.set_xticks([31.,32.,33.,34.,35.,36.,37.,38.,39.,40.]);ax.set_yticks([4,8,12,16,20])
    ax.legend(loc='upper center',bbox_to_anchor=(.405,.98),prop=font(9),frameon=True,facecolor=bg,edgecolor=bg,framealpha=1,ncol=3,handlelength=1.5,columnspacing=1.)
    note(fig,.077,.18,'南纬（度）   ·   虚线另加全程逐渐减速 0.035 马赫，超出图框的高分省略',10,muted)
    ax=axes(fig,[.65,.237,.273,.413])
    ax.plot(f.mach,f.south,color=teal,lw=1.7)
    ax.scatter(f.mach,f.south,color=teal,s=42,zorder=3)
    for q in f.itertuples():
        label(ax,q.mach,q.south+.24,f'{q.score_dense:.2f}',10,rust,True,ha='center')
    ax.set_xlim(.772,.848);ax.set_ylim(34.25,38.95);ax.set_yticks([35,36,37,38],['35°S','36°S','37°S','38°S'])
    ax.set_xticks([.78,.80,.82,.84])
    note(fig,.615,.18,'初始马赫数    ·    点上方的数字为综合分，越低越好',10,muted)
    note(fig,.055,.105,'同为 FL400、允许一次改向，初始速度 0.80 和 0.83 的两例相差约 1.61° 纬度，得分却只差 0.01 以内。',12,ink,True)
    note(fig,.055,.055,'图中是约 00:19 的条件解。右图均匀降速 0.035 马赫。分数差没有换算成坠落概率。',10,muted)
    save(fig,ROOT/'schedule')
if __name__=='__main__':main()
