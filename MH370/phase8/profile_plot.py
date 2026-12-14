"""Figures derived from the segment comparisons and conditional south profiles."""
from ga_check import *
from figstyle import *
import matplotlib.ticker as mt
def source():
    f=start('08   /   雷达与通信','时间均为 UTC     •     距离为海里',
        '“距北海 195 海里”更接近重现时刻',
        '按相同速度在两端之间插值，18:15:25 距机场参考点约 195.5 海里。到 18:22:12 已经相隔约 253 海里。')
    a=axes(f,[.083,.456,.507,.242],'both')
    b=axes(f,[.664,.456,.285,.242],'both')
    c=axes(f,[.083,.140,.866,.190],'y')
    left,right=refpoints()
    x,y=left['GA'];u,v=right['GA_line']
    dist=nm((x,y),(u,v));angle=GEOD.inv(x,y,u,v)[0]
    t=np.linspace(110.257,1332.207,201)
    xy=np.array([forward((x,y),angle,dist*(s-t[0])/(t[-1]-t[0])) for s in t])
    g=pd.read_csv(ROOT/'ga_range.csv').iloc[0]
    arc=np.array([forward(WMKB,az,195.) for az in np.arange(251,314,.2)])
    a.plot(*arc.T,c=rust,ls='--',lw=1.5);a.plot(*xy.T,c=blue,lw=2.6)
    a.scatter([x,u],[y,v],s=49,color=blue,zorder=5)
    a.scatter(g.x1815,g.y1815,color=rust,zorder=5,s=60)
    a.scatter(*WMKB,color=ink,marker='^',zorder=5,s=49)
    a.set(xlim=(96.,100.6),ylim=(5.16,6.84),yticks=[5.5,6,6.5],xticks=[96,97,98,99,100])
    label(a,96.13,6.19,'18:22:12',10,blue,True)
    label(a,97.35,6.46,'18:15:25',10,rust,True)
    label(a,97.33,5.37,'195 海里',10,rust)
    label(a,98.85,5.88,'18:01:50',10,blue,True)
    label(a,100.37,5.72,'北海机场',10,ink,False,ha='right')
    b.plot(*np.array([NILAM,MEKAR,VAMPI]).T,c=muted,lw=1,ls='--')
    names=['GA_line','map43','after','north','MEKAR']
    for i,(name,offset,col,title) in enumerate(zip(names,[(.005,.022),(-.009,-.053),(.022,.016),(-.018,.018),(-.073,-.035)],
                                      [blue,teal,rust,rust,ink],['GA 端点','图 4.3','过点 10','正北 10','MEKAR'])):
        w,z=right[name]
        b.scatter(w,z,c=col,s=29 if i!=2 else 55,marker='o' if i!=2 else '+',zorder=5)
        label(b,w+offset[0],z+offset[1],title,10,col,i<2)
    b.set(xlim=(96.255,96.566),ylim=(6.44,6.73),yticks=[6.45,6.55,6.65],xticks=[96.3,96.4,96.5])
    for ax in [a,b]:
        ax.xaxis.set_major_formatter(mt.StrMethodFormatter('{x:g}°E'))
        ax.yaxis.set_major_formatter(mt.StrMethodFormatter('{x:g}°N'))
    r=np.array([nm(WMKB,p) for p in xy])
    c.plot(t,r,c=blue,lw=2);c.axhline(195,c=rust,ls='--',lw=1.25)
    c.scatter([925,1332.207],[g.airport_1815,g.airport_1822],color=[rust,blue],s=47,zorder=5)
    label(c,889,207,'195.5',11,rust,True,ha='right')
    label(c,1289,254,'253.1',11,blue,True,ha='right')
    c.set(xlim=(85,1350),ylim=(72,272),yticks=[100,150,195,250],xticks=[110.257,360,660,925,1140,1332.207])
    c.xaxis.set_major_formatter(mt.FuncFormatter(lambda x,i:utc(x)[:8]))
    note(f,.074,.738,'01     两端之间的等速示例',12,ink,True)
    note(f,.653,.738,'02     末段位置的不同读法',12,ink,True)
    note(f,.074,.371,'03     到机场参考点的地表距离',12,ink,True)
    note(f,.075,.057,'GA 公开连线只有两个端点。等速、机场参考点及时间配对均为假设。两图坐标轴比例不同，不能从图上量角。',10,muted)
    save(f,ROOT/'reappearance')
def profiles():
    d=pd.read_csv(ROOT/'profiles.csv.gz')
    f=start('08   /   卫星与地磁','19:41–00:19 UTC     •     末次通信纬度',
            '一次小幅改向，能让最低残差位置移动数百公里',
            '基线采用 FL350、ERA5 与固定马赫数。每一个纬度都重新估计经度、速度和方向，23:14 电话只用来检验。')
    a=axes(f,[.075,.475,.595,.216],'both')
    b=axes(f,[.075,.151,.595,.202],'both')
    def line(ax,key,mode,color,column,style='-',marker=True):
        row=d[(d['mode']==mode)&(d.case==key)&(d.flag==0)]
        ax.plot(row.south,row[column],lw=2.1,color=color,ls=style,zorder=4)
        h=row.loc[row.score.idxmin()]
        if marker:ax.scatter(h.south,h[column],s=55,c=color,zorder=6,edgecolors='white')
        return h
    for j,(c,m,k,style,name) in enumerate([('base','geodesic',blue,'-','大圆'),('base','track',muted,'--','固定真航迹'),
            ('base','heading',amber,'-.','固定真航向'),('base','magtrack',teal,'-','固定磁航迹'),
            ('base','magheading',ink,':','固定磁航向')]):
        p=line(a,c,m,k,'score',style)
        y=.669-j*.043
        note(f,.711,y,name,11,k,True);note(f,.865,y,f'{p.south:.2f}°S',11,k)
    for j,(c,k,style,name) in enumerate([('base',blue,'-','基线'),('NCEP_wind',muted,'--','改用 NCEP 风'),('angle1',rust,'-','21:10 改向一次')]):
        p=line(b,c,'geodesic',k,'score',style)
        y=.328-j*.049
        note(f,.711,y,name,11,k,True);note(f,.865,y,f'{p.south:.2f}°S',11,k)
    for ax in [a,b]:
        ax.set(xlim=(22,41),xticks=[22,25,28,31,34,37,40])
        ax.xaxis.set_major_formatter(mt.StrMethodFormatter('{x:g}°S'))
    a.set(ylim=(0,60),yticks=[0,15,30,45,60]);b.set(ylim=(0,12),yticks=[0,3,6,9,12])
    note(f,.074,.739,'01     五种不改向的假设   /   加权残差平方和',12,ink,True)
    note(f,.074,.402,'02     大圆模式下的变化   /   纵轴放大五倍',12,ink,True)
    note(f,.711,.738,'模式',11,muted);note(f,.865,.738,'最低处',11,muted)
    note(f,.711,.155,'改向时刻是试选值，\n额外参数有利于降低残差。',10,muted)
    note(f,.072,.056,'分数越低越贴合参与拟合的观测。曲线超出上限处截断。未计入北段接续与油耗，不表示坠点概率。',10,muted)
    save(f,ROOT/'profiles')
if __name__=='__main__':source();profiles()
