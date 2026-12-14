from archive_reports import *
import sys
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def main():
    f=start('15   /   2018 年进度图','2018 年 1 月至 5 月    ·    马来西亚交通部',
        '一条细线与着色边缘重合，第 10 期明显变浅',
        '在第 9 期图中，细痕中心与 2024 年提案图的 B 线相符。仅将旧图缩小，无法完整重现下一期的颜色变化。')
    note(f,.073,.729,'A    穿过 B 线的颜色剖面',14,ink,True)
    a=axes(f,[.083,.226,.39,.418],'both')
    d=pd.read_csv(ROOT/'strips.csv.gz')
    t=d[(d.model=='terrain')&(d.k=='B')]
    for i,(n,c,k) in enumerate([(5,blue,'第 5 期'),(9,rust,'第 9 期'),(10,teal,'第 10 期')]):
        r=t[t.n==n]
        a.plot(r.y+1.4,r.value,lw=2.3,color=c,zorder=3)
        note(f,.084+i*.105,.676,'━  '+k,10,c,True)
    a.set_xlim(-5.2,5.2)
    a.axvspan(-.18,.18,alpha=.50,color=fog)
    a.set_ylim(-.05,1.13)
    a.set_xticks([-4,-2,0,2,4])
    a.set_yticks([0,.25,.5,.75,1.])
    label(a,0,-.277,'距第 9 期细痕的横向距离（km）',10,muted,ha='center')
    label(a,0,.17,'细痕',10,rust,True,ha='center')
    label(a,-4.62,.47,'西北侧',10,muted)
    label(a,4.23,.47,'东南侧',10,muted,ha='right')
    note(f,.078,.108,'纵轴为颜色投影，0 近似蓝色底图，1 近似绿色填充。',10,muted)
    note(f,.078,.076,'横轴取地形配准后向西北 1.4 km 处为零。',10,muted)
    note(f,.537,.729,'B    细痕和三条分隔线的对比度',14,ink,True)
    a=axes(f,[.563,.226,.359,.418],'y')
    d=pd.read_csv(ROOT/'resize.csv')
    df=d[(d.n==d.source)&(d.feature.isin(['seam','SW_bar','NE_bar','SE_bar']))].copy()
    cols=['seam','SW_bar','NE_bar','SE_bar']
    for i,(label_,c) in enumerate([('第 9 期',rust),('缩放模拟',blue),('第 10 期',teal)]):
        h=df[df.n==9] if i==0 else df[df.n==10] if i==2 else d[(d.n==10)&(d.source==9)&(d.sigma==.3)&(d['shift']==-.5)]
        q=h.set_index('feature').loc[cols]
        x=np.arange(4)+(i-1)*.24
        a.bar(x,q.depth,width=.217,color=c)
        label(a,x[0],q.depth.iloc[0]+.045,f'{q.depth.iloc[0]:.2f}',9,c,True,ha='center')
        note(f,.561+i*.115,.676,'■  '+label_,10,c,True)
    a.set_ylim(0,2.1);a.set_xticks(np.arange(4),['细痕','西南','东北','东南'],fontproperties=font(10))
    label(a,1.5,-.388,'缩放参数只参考右侧三条分隔线',10,muted,ha='center')
    note(f,.537,.108,'相邻底色值减去线中心最低值。黑色墨线可超过 1。',10,muted)
    note(f,.537,.076,'实际变化也可能来自描边、图层或补入已处理的资料。',10,muted)
    note(f,.055,.03,'来源    马来西亚 MH370 Operational Search Update 第 5、9、10 期，图 2。仅比较图案，所有数值都不代表声呐探测概率。',10,muted)
    save(f,ROOT/'seam')
def area():
    f=start('15   /   原图的局限','马来西亚交通部    ·    2018 年第一次调查区',
        '进度图能显示大范围推进，难以精确量面积',
        '同一套颜色标准在不同期会高估或低估。三处有水下摄像日期的地质构造，母船当天均有接近记录。')
    a=axes(f,[.093,.222,.411,.456],'y')
    x=pd.read_csv(ROOT/'areas.csv')
    s=x.groupby('n').area.agg(['min','max'])
    y=x.query('color==60 and closing==1')
    a.fill_between(s.index,s['min']/1000.,s['max']/1000.,color=aqua,alpha=.27)
    a.plot(y.n,y.reported/1000.,color=ink,marker='o',ms=4,lw=2.,zorder=3)
    t=pd.read_csv(ROOT/'time_masks.csv').query('cut==65 and threshold==25')
    a.plot(t.n,t.original/1000,color=rust,marker='.',ms=5,lw=1.4)
    a.axvline(8,color=muted,ls=':',lw=1)
    label(a,8.55,13,'第 8 期正文提到\\n额外区域计入总数',10,muted,True)
    a.set_xlim(.8,18.2);a.set_ylim(0,42);a.set_xticks([1,3,5,7,9,11,13,15,17])
    label(a,9.5,-6.15,'周报期数',10,muted,True,ha='center')
    note(f,.073,.73,'A    一区着色与通报面积（千 km²）',14,ink,True)
    note(f,.079,.106,'━   正文口径',10,ink,True)
    note(f,.19,.106,'■   九种图面估计范围',10,teal,True)
    note(f,.355,.106,'━   原计划框内试算',10,rust,True)
    note(f,.565,.73,'B    已调查目标距最近小时船位（km）',14,ink,True)
    a=axes(f,[.651,.222,.258,.456],'x')
    y=pd.read_csv(ROOT/'encounters.csv')
    d=y[y.window.isin(['same_date','through_report'])]
    for i,z in enumerate(d.itertuples()):
        c=rust if i<2 else teal
        a.hlines(i,0,z.near_km,lw=2,color=c);a.scatter(z.near_km,i,s=55,c=c)
        label(a,z.near_km+.17,i,f'{z.near_km:.2f}',10,c,True,va='center')
    a.set_xlim(0,5.3);a.set_ylim(4.6,-.6)
    a.set_yticks(range(5),['第 2 期图 1','第 2 期图 2','P12','P13','P14'],fontproperties=font(10))
    note(f,.561,.134,'橙色使用截至该期的历史点，航次中有一次 79 小时间隔。',10,muted)
    note(f,.561,.097,'绿色取摄像日期的 24 个 UTC 整点，照片时区未独立核实。',10,muted)
    note(f,.055,.035,'来源    马方 2018 年进度图、Frederik Lilani 框线、MH370-CAPTION 船位。第 2 期图 1 的北坐标存在排印疑点，采用第一个小数点多余的解释。',10,muted)
    save(f,ROOT/'weekly')
if __name__=='__main__':main();area()
