"""Plot a direct overlay and a table consistency test. See REPORT.md."""
from arrival import *
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def main():
    f=start('14   /   水声','2014 年 3 月 8 日    ·    UTC    ·    WGS84',
       '同一方位能穿过候选点，到时却对不上',
       '左图把表中信号与三组末段示例放在同一坐标系。右图逐行留出，检查论文所列时差能否使用同一个起点。')
    ax=axes(f,[.091,.199,.411,.488],'both')
    yz=np.arange(20.,41.02,.02)
    s,x=nodes(20000)
    b,d=bearing(np.interp(yz,s,x),-yz)
    ax.fill_between(b,(T0+d/1500.)/60.,(T0+d/1486.)/60.,color=aqua,alpha=.4)
    ax.plot(b,(T0+d/1500.)/60.,lw=1,color=teal)
    ax.plot(b,(T0+d/1486.)/60.,lw=1,color=teal)
    for v in (25,30,35,40):
        j=abs(yz-v).argmin()
        ax.scatter(b[j],(T0+d[j]/1486.)/60.,color=teal,s=14)
        label(ax,b[j]+1,(T0+d[j]/1486.)/60.+.35,str(v)+'°S',10,teal)
    a=pd.read_csv(ROOT.parent/'phase8/continuations.csv.gz')
    dd,rr=bearing(a.lon.values,-a.south.values)
    ax.scatter(dd,(T2+a.seconds2+rr/1493.)/60.,s=2,alpha=.18,color=blue,edgecolor='none')
    q=published().query('source=="Table1"')
    for p in q.itertuples():
        if p.bearing<245 or p.bearing>330:continue
        imp=p.bearing in [260.41,268.24,306.18]
        ax.scatter(p.bearing,p.t/60.,s=60 if imp else 36,color=rust if imp else ink,edgecolor='white',lw=.9,zorder=5)
    ax.plot([261,267],[49.95,51.45],lw=1,color=rust)
    label(ax,268,51.35,'260.41°',11,rust,True)
    label(ax,266.8,38.0,'268.24°',11,rust,True,ha='right')
    label(ax,303.8,54.3,'306.18°',11,rust,True,ha='right')
    ax.set_xlim(245,331);ax.set_ylim(35,56.45)
    ax.set_yticks(range(36,57,4),['00:'+str(i) for i in range(36,57,4)])
    ax.set_xticks(range(250,331,10))
    note(f,.09,.73,'A    到达时刻与方位角（°）',14,ink,True)
    note(f,.09,.129,'绿线为第七弧即时发声，蓝点为末段示例，深色及橙色为论文记录。',10,muted)
    note(f,.09,.092,'图内 17 条，另 2 条超出横轴。蓝点仅示意取声速 1,493 m/s。',10,muted)
    ax=axes(f,[.631,.199,.30,.488],'x')
    t=pd.read_csv(ROOT/'jackknife.csv')
    p=t.query('ft==20000 and dx==0 and dy==0 and key=="1500"').copy()
    p['label']=p.t.map(lambda t:'00:%02d:%02d'%(t//60,t%60))
    p.loc[p.t==3156,'label']+=['  A','  B']
    p=p.sort_values(['t','deg'],ascending=True).reset_index(drop=True)
    ax.set_xscale('symlog',linthresh=5.0,linscale=1.45)
    ax.axvspan(-5,5,color=fog,alpha=.64)
    ax.axvline(0,color=muted,lw=.8)
    ax.set_xticks([-500,-100,-20,-5,0,5,20],['−500','−100','−20','−5','0','5','20'])
    for j,r in p.iterrows():
        imp=abs(r.error)>30
        col=rust if imp else (teal if abs(r.error)<5 else ink)
        ax.hlines(j,r.error,0,color=col,lw=1.15)
        ax.scatter(r.error,j,color=col,s=44 if imp else 25,zorder=3)
        if imp:label(ax,r.error*.84,j-.43,f'{r.error:.1f} 秒',10,col,True)
    ax.set_xlim(-830,29);ax.set_ylim(len(p)-.4,-.92)
    ax.set_yticks(np.arange(len(p)),p.label,fontsize=9)
    note(f,.575,.73,'B    用另外 17 行校准后的偏差（秒）',14,ink,True)
    note(f,.574,.129,'有时差的 18 行中有 14 行在 ±5 秒内。阴影外横轴为对数。',10,muted)
    note(f,.574,.092,'同秒两条记录 A、B 分别为 324.26°、329.51°。',10,muted)
    note(f,.055,.04,'来源    Kadri (2024) 表 1、马方通信日志、项目第八阶段。基准为 20,000 英尺。到时检验假定一入水就发声，不作声源鉴定。',10,muted)
    save(f,ROOT/'bearings')
if __name__=='__main__':main()
