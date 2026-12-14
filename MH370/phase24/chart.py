from context import *
sys.path.insert(0,str(D.parent))
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
def plot():
    _,x,y=load('commercial')
    data=field('bounded')
    q=pd.read_csv(D.parent/'phase22'/'bright.csv.gz')
    b=pd.read_csv(D.parent/'phase25'/'geographic.csv.gz')
    p=b[b.ship & (b.hours.abs()<=24)].copy()
    ais=LinearSegmentedColormap.from_list('density',['#f0f5f5','#c8e4e2','#8dc2c6','#588f9d','#2c5c73','#142f45'])
    f=start('24–25','苏门答腊岛西北    /    2012–2020','海面亮点周围有商船活动，交通密度难以辨别光源',
            '底图为 2015–2021 年商业船舶相对活动指标，颜色越深活动越多。圆点表示不同夜晚达到门槛的光源，橙色星号为事发点。',8.7)
    note(f,.055,.727,'对照夜的强光与过境前后一天的船位',14,ink,True)
    note(f,.537,.727,'事发点附近 50 公里',14,ink,True)
    for k in [0,1]:
        if k==0:
            box=(91.6,96.65,2.85,7.90)
            ax=axes(f,[.05,.163,.42,.51],grid=False)
        else:
            box=(93.66,94.60,4.90,5.84)
            ax=axes(f,[.531,.163,.42,.51],grid=False)
        xmin,xmax,ymin,ymax=box
        col=np.where((x>=xmin-.05)&(x<=xmax+.05))[0]
        row=np.where((y>=ymin-.05)&(y<=ymax+.05))[0]
        a=data[np.ix_(row,col)].copy()
        coast=sn.shore(x[col][None,:],y[row][:,None])
        a[coast<1.]=np.nan
        ax.imshow(a,extent=(x[col[0]]-.0025,x[col[-1]]+.0025,y[row[-1]]-.0025,y[row[0]]+.0025),
           cmap=ais,origin='upper',interpolation='bilinear',vmin=0,vmax=4.4)
        ax.contour(x[col],y[row],coast,levels=[1.,40.],colors=[muted,muted],linestyles=['-','--'],linewidths=[.8,.6])
        h=q[q.delta!=0]
        ax.scatter(h.x,h.y,s=13 if k==0 else 26,color=rust,alpha=.65 if k==0 else .85,edgecolor='white',lw=.45,zorder=3)
        ax.scatter(p.lon,p.lat,marker='D',color='#ffcc5f',s=34,edgecolor=ink,lw=.65,zorder=4)
        if k==1:
            for r in [10,22,50]:ax.add_patch(Circle(BASE,r/110.8,fill=False,lw=.8,ls='--',ec=ink,alpha=.65))
            label(ax,94.14,5.37+.202,'22 km',10,ink,True)
            label(ax,94.14,5.37+.409,'50 km',10,ink,True)
            for dt0,xy in [(384,(94.33,5.39)),(1120,(94.38,5.06))]:
                d=q[(q.delta==dt0)&(q.last6_peak<1.)]
                if d.empty:continue
                r=d.iloc[0]
                ax.plot([r.x,xy[0]],[r.y,xy[1]],c=rust,lw=.75)
                label(ax,xy[0],xy[1],str(r.date)[0:4]+' 年',9,rust,True)
        else:ax.add_patch(Circle(BASE,50/110.8,fill=False,lw=1.1,ec=ink))
        ax.scatter([BASE[0]],[BASE[1]],marker='*',s=190,c='#ff853a',edgecolor='white',lw=1.1,zorder=6)
        ax.set_xlim(xmin,xmax);ax.set_ylim(ymin,ymax)
        ax.set_xticks([92,93,94,95,96] if k==0 else [93.8,94.,94.2,94.4],labels=(['92°E','93°E','94°E','95°E','96°E'] if k==0 else ['93.8°E','94°E','94.2°E','94.4°E']))
        ax.set_yticks([3,4,5,6,7] if k==0 else [5.,5.2,5.4,5.6,5.8],labels=(['3°N','4°N','5°N','6°N','7°N'] if k==0 else ['5°N','5.2°N','5.4°N','5.6°N','5.8°N']))
        ax.set_aspect(1.005)
    note(f,.055,.08,'黄菱形为 NOAA ICOADS 船舶报告。同一艘船可能留下多条记录。离岸 40 公里以内未纳入夜光检验。',11,ink)
    note(f,.055,.039,'来源   World Bank / IMF、World Bank Light Every Night、NOAA / NCEI、GSHHG。高值封顶后平滑。各海格可观测夜晚数量不同。',10,muted)
    save(f,D/'traffic')
if __name__=='__main__':plot()
