from pairs import *
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
def plot():
    q=pd.read_csv(ROOT/'pairs.csv')
    s=pd.read_csv(ROOT/'shapes.csv.gz').set_index('id')
    data=pd.read_csv(ROOT/'profiles.csv.gz').query("source=='DHJ' and part=='all'")
    d=pd.read_csv(ROOT/'alignment.csv').query("part=='all'")
    b,m=pd.read_csv(ROOT/'peaks.csv').iloc[0][['origin','pitch']]
    e=pd.read_csv(ROOT/'edge_test.csv').query("method=='both'").set_index('lo')
    fig=start('13A','GA    /    5 m 展示拼图','成对的长方形空白，横跨同一条窄带','下图白灰色为海底回波图的相对亮度，橙色为本仪器无显示值的区域。每幅边长 2.5 公里，北朝上，各图单独拉伸。',10.5)
    cm=LinearSegmentedColormap.from_list('sonar',['#0b2c40','#50778a','#afc3c5','#fcfcf8']).with_extremes(bad='#ec9238')
    with ExitStack() as stack:
        files=opens(stack)
        for j,lo in enumerate(['B0086','B0092','B0014','B0047']):
            t=q[q.lo==lo].iloc[0]
            a=s.loc[lo];r=s.loc[t.hi]
            val=gd.window(files[t.pair_source],(a.cx+r.cx)*.5,(a.cy+r.cy)*.5,1250.)
            patch=val.astype(float);patch[~usable(val)]=np.nan
            x=.055+j*.226
            note(fig,x,.742,t.pair_source+'   '+lo+' · '+t.hi,11,ink,True)
            ax=fig.add_axes([x,.452,.207,.276])
            ax.imshow(patch,cmap=cm,vmin=np.nanpercentile(patch,2),vmax=np.nanpercentile(patch,98),extent=(-1250,1250,-1250,1250))
            ax.add_patch(Rectangle((-1190,-1130),700,375,color=ink,alpha=.78))
            ax.plot([-1100,-600],[-1030,-1030],color='white',lw=3)
            ax.text(-1100,-932,'500 m',color='white',fontsize=10,weight='bold')
            ax.axis('off')
            note(fig,x,.426,'中心间距 %.0f m   ·   偏差 %.0f m'%(t.separation,abs(e.loc[lo].pred)),10,muted)
    note(fig,.055,.362,'从正常图像读取的 DHJ 横向亮度变化',13,ink,True)
    note(fig,.945,.362,'竖线为拟合出的 1.70 km 周期     /     橙色圆点为配对中点',10,muted,ha='right')
    ax=axes(fig,[.082,.16,.861,.152])
    val=data.resid.where(data.n>=70)
    ax.plot(data.metres/1000,val,lw=1.2,c=blue)
    for j in range(7):
        ax.axvline((b+j*m)/1000,color=teal,ls='--',lw=.95)
    t=d[d.line<7]
    ax.scatter(t.mid/1000,np.interp(t.mid,data.metres,val),s=56,c=rust,zorder=4,ec='white')
    ax.set_xlim(31.5,43.25);ax.set_ylim(-36,27);ax.set_yticks([-30,0,20])
    note(fig,.945,.102,'距 GA 第七弧东南侧的垂直距离  /  km',10.5,muted,ha='right')
    note(fig,.055,.102,'上排偏差指局部双边缘法估计的中心与两块空白的中点之差。',10.4,muted)
    note(fig,.055,.052,'原始图层 © 澳大利亚、马来西亚及中华人民共和国政府，2018，CC BY 4.0。本图裁切、调色及重新取样，不能识别未公开的实际测线状态。',10,muted)
    save(fig,ROOT/'patterns')
def figure2():
    z=pd.read_csv(ROOT/'go_control.csv').query("scope=='local' and radius==0")
    e=pd.read_csv(ROOT/'edge_control.csv').query("source=='Go' and nominal and method=='both' and scope=='all'").iloc[0]
    q=pd.read_csv(ROOT/'edge_test.csv').query("source=='Go' and nominal and method=='both'")
    d=pd.read_csv(ROOT/'go_test.csv').query("sector>=0 and shift==0")
    u=q.merge(d[['lo','hi','distance']],on=['lo','hi'],validate='one_to_one').sort_values('minimum',ascending=False)
    fig=start('13B','Go Phoenix   /   方法检验','一条识别规则，换到另一套图像会怎样','31 对中心相距 600–850 m 的空白，先按较小一块的内接半径从大到小排列。点越低，估计位置与配对中点越接近。',8.6)
    ax=axes(fig,[.09,.27,.845,.385])
    ax.axhspan(-45,100,color='#d8ebe7',zorder=-1)
    x=np.arange(1,len(q)+1)
    ax.plot(x,u.distance,'o',mec=blue,mfc='none',ms=7,mew=1.5)
    ax.plot(x,u.pred.abs(),'o',color=rust,ms=5.5)
    ax.axvline(2,lw=.8,c=muted,ls='--')
    ax.set_yscale('symlog',linthresh=100)
    ax.set_xlim(.3,31.7);ax.set_ylim(-10,21000)
    ax.set_yticks([0,100,300,1000,3000,10000],['0','100','300','1,000','3,000','10,000'])
    ax.set_xticks([1,2,5,10,15,20,25,30])
    note(fig,.075,.733,'○  固定亮带规则   3 / 31 在 100 m 内',12,blue,True)
    note(fig,.46,.733,'●  改用局部两侧边缘   14 / 31 在 100 m 内',12,rust,True)
    note(fig,.075,.684,'偏差  /  m',10.5,muted)
    note(fig,.94,.212,'配对顺序',10.5,muted,ha='right')
    note(fig,.075,.15,'第 2 对有故障标注，两个方法都未找到中点。改法前没看过图像的 27 对中，有 12 对在 100 m 内。',12,ink,True)
    note(fig,.075,.075,'局部方法是在查看若干图像后补充的。31 对使用过同一张底图，配对也可能共用同一块空白，不能据此估计设备故障检出率。',10.5,muted)
    print('max distance',u.distance.max())
    save(fig,ROOT/'transfer')
if __name__=='__main__':plot();figure2()
