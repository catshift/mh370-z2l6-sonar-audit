from gaps import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle
from scipy.ndimage import gaussian_filter
def fp(n,b=False):
 return FontProperties(fname='C:/Windows/Fonts/msyh'+('bd' if b else '')+'.ttc',size=n)
bg='#f2f6f7';ink='#112c40';teal='#056e70';grey='#37566b';copper='#b14b21';sea='#06293f'
def caption(x,y,s,n=11,b=False,c=ink):
 f.text(x,y,s,fontproperties=fp(n,b),va='center',color=c)
def save(name):
 f.savefig(name+'.png',dpi=175);f.savefig('preview_'+name+'.png',dpi=80)
def start(title,note):
 global f
 f=plt.figure(figsize=(14,9),facecolor=bg)
 caption(.054,.946,'MH370     /     南印度洋调查     02',13,True,teal)
 caption(.839,.946,'2026 年 12 月 12 日',10,False,grey)
 caption(.052,.872,title,23,True)
 caption(.054,.81,note,12,False,grey)
def setup(ax,x,y):
 ax.set_xlim(-5.15,5.15);ax.set_ylim(-5.15,5.15);ax.set_aspect('equal')
 ax.set_xticks([]);ax.set_yticks([])
 for s in ax.spines.values():s.set_visible(False)
 ax.add_patch(Circle((0,0),5,fc='none',lw=1.1,ec='white',alpha=.95))
 ax.plot([-4.55,-2.55],[-4.62,-4.62],c='white',lw=2)
 ax.text(-4.55,-4.37,'2 km',color='white',weight='bold',fontsize=10,bbox=dict(fc=sea,ec='none',pad=2))
 ax.text(4.3,4.28,'N ↑',c='white',fontsize=11,ha='center',bbox=dict(fc=sea,ec='none',pad=3))
start('一处海底陡坡，旧声呐图上有多少空白？','中心为南纬 34.52°、东经 93.84°，白圈半径 5 公里。两图位置与比例相同，均未纳入后续水下机器人作业数据。')
i,g,(a,blank,large,ang,x,y)=getarea('ridge',93.84,-34.52,14)
extent=(x[0],x[-1],y[-1],y[0])
L=f.add_axes([.044,.197,.439,.54],facecolor=sea)
R=f.add_axes([.514,.197,.439,.54],facecolor=sea)
L.imshow(a,extent=extent,interpolation='nearest');setup(L,x,y)
L.contour(x,y,large,levels=[.5],colors=['#18ffff'],linewidths=.85)
R.imshow(ang,cmap='magma',extent=extent,vmin=0,vmax=40,interpolation='nearest');setup(R,x,y)
R.contour(x,y,large,levels=[.5],colors=['#18ffff'],linewidths=1.1)
for ax in (L,R):
 ax.annotate('0.50 km²',(-1.7,-1.10),(-3.55,1.45),ha='center',color='white',fontsize=11,weight='bold',bbox=dict(fc=sea,pad=4,ec='none'),arrowprops=dict(arrowstyle='->',lw=1.6,color='#18ffff'))
caption(.09,.761,'澳方早期声呐图   /   深蓝色为透明区域',12,True)
caption(.56,.761,'海床坡度   /   浅色更陡，黄色接近或超过 40°',12,True)
caption(.09,.161,'圈内透明像素约占 6.6%，合计约 5.2 平方公里。',11,True)
caption(.56,.161,'约 55% 的透明像素落在坡度超过 15° 的区域。',11,True)
caption(.055,.102,'青色轮廓标出最大的连续空白。地图空白可以来自采集或制图过程，不能证明这里漏搜或存在飞机残骸。',11,False,grey)
caption(.055,.05,'来源为 Geoscience Australia、澳大利亚及马来西亚和中国政府。MH370 Phase 2 声呐图与 2017 年测深网格，CC BY 4.0。',9,False,grey)
save('slope')
start('卫星数据能把纬度缩小到哪里？','每个纬度都重新拟合航向、速度和经度。图中纵轴为各自相对最低分的增量，越低越符合相应模型，不能换算成坠机概率。')
ax=f.add_axes([.095,.32,.84,.403],facecolor=bg)
d=pd.read_csv('routecheck.csv')
for sel,c,style,lab in [('base',teal,'-','固定地面航迹'),('turn',copper,'-','允许一次转向'),('calm','#788b9d','--','无风对照')]:
 q=d[d.case==sel].sort_values('lat',ascending=False)
 xx=-q.lat;yy=q.score-q.score.min()
 ax.plot(xx,yy,c=c,lw=2.3,ls=style,label=lab);ax.scatter([xx.iloc[yy.argmin()]],[0],s=53,c=c,zorder=8)
ax.set_xticks(np.arange(30,41),[str(i)+'°S' for i in range(30,41)])
ax.set_xlim(30,40);ax.set_ylim(-.25,8);ax.set_yticks([0,2,4,6,8]);ax.grid(axis='y',alpha=.24);ax.tick_params(length=0,labelsize=10,pad=8,labelcolor=grey)
for spine in ax.spines.values():spine.set_visible(False)
ax.legend(loc='upper right',frameon=False,ncol=3,prop=fp(11),bbox_to_anchor=(1,1.19))
caption(.094,.752,'相对误差分数',10,True)
for i,(lab,val,col) in enumerate([('无风对照','35.00°S','#647b8f'),('固定地面航迹','38.25°S',teal),('允许一次转向','37.50°S',copper)]):
 caption(.1+i*.295,.218,lab,12,True,col)
 caption(.1+i*.295,.169,val,19,True,col)
caption(.056,.095,'曲线只展示 30°S 至 40°S。两条有风曲线的最低点附近都很平缓。加入留出的 UTC 23:14 通话重新评分，最低点分别移到 37.50°S 和 36.75°S。',10,False,grey)
caption(.056,.048,'数据来自 Inmarsat 研究团队与 NOAA NCEP/NCAR 再分析资料。末次通信位置与实际撞击点可能相距数十公里。',9,False,grey)
save('tracks')
