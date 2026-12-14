"""Analytic display: limited numeric measurements from a historical work map, and line offsets."""
from compare86 import *
sys.path.insert(0,str(ROOT))
import figstyle as fs
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
def make():
    f=fs.start('85–86','跨年份核对    /    合订本第 2、66、74 页',
      '四段成对白块在 2015 年的作业图中已经可见',
      '用候选带外的海底纹理定位 GP-036 小图。下排方格为该图各像素的亮度，橙线由后来发布的 5 米图独立投影。',10.7)
    d=pd.read_csv(ROOT/'phase85'/'distances.csv')
    p=pd.read_csv(ROOT/'phase85'/'plan.csv').sort_values('s')
    top=fs.axes(f,[.090,.595,.832,.153])
    for sign,col,k in [(-1,fs.muted,'Z2L4'),(1,fs.muted,'Z2L8'),(0,fs.teal,'Z2L6')]:
        q=pd.read_csv(ROOT/'phase85'/'lookup.csv')
        if sign:
            a=__import__('register85').labels2()
            a=a[a.line==6+sign*2]
            aa=a.groupby(np.floor(a.s*2)/2)[['s','c']].median()
            top.plot(aa.s,aa.c,c=col,lw=1.3)
        else:
            aa=p.query("page==2")
            top.plot(aa.s,aa.c,c=col,lw=2.4)
            x=p.query('page==66').iloc[0]
            top.plot([x.s,aa.s.iloc[0]],[x.c,aa.c.iloc[0]],c=col,lw=1.7,ls='--')
            top.scatter(x.s,x.c,c=col,s=40)
        fs.label(top,54,5.19+sign*1.6,k,10,col,True,va='center')
    top.scatter(d.s,d.c,c=fs.rust,s=23,zorder=4)
    for z in q.itertuples():
        fs.label(top,z.s,z.c+.37,'%02d'%z.block,10,fs.rust,True,ha='center')
    top.set(xlim=(-28,60),ylim=(2.77,7.55),yticks=[3,4,5,6,7],xticks=[-20,-10,0,10,20,30,40,50])
    fs.label(top,-25,3.80,'第 66 页',10,fs.teal,False,ha='left')
    fs.label(top,-10,3.24,'虚线为两图间插值',10,fs.muted)
    fs.note(f,.061,.766,'跨弧距离（km）',10,fs.muted)
    fs.note(f,.915,.537,'沿弧距离（km）',10,fs.muted,ha='right')
    fs.note(f,.060,.493,'2015 年 2 月 21 日   /   每格约 204 米',13,fs.ink,True)
    fs.note(f,.934,.493,'橙线圈出 9 × 9 恒值 243 核心',11,fs.rust,True,ha='right')
    v=pd.read_csv(P86/'fit.csv').query('page==74 and fold==-1 and not rotate').iloc[0]
    a=pd.read_csv(P86/'matches.csv').query('page==74 and fold==-1 and not rotate and frac>0')
    rgb=pic(74).mean(2)
    cmap=LinearSegmentedColormap.from_list('depth',['#06273a','#23475d','#548495','#b7d8d8','#faf9e8'])
    doc=json.loads((ROOT/'phase82'/'panels.geojson').read_text(encoding='utf8'))
    for j,g in enumerate([3,4,5,6]):
        t=a[a.block==g]
        xc=round(t.x.mean());yc=round(t.y.mean())
        l=.061+.225*j
        ax=f.add_axes([l,.195,.196,.245])
        ax.imshow(rgb,cmap=cmap,interpolation='nearest',vmin=25,vmax=245)
        for item in doc['features']:
            if item['properties']['id'] not in t.id.values:continue
            for ring in item['geometry']['coordinates'][:1]:
                e,n=UTM(*np.array(ring).T)
                x,y=uvp(74,e,n,params(v))
                ax.plot(x,y,color='#ff712e',lw=1.45)
        ax.set(xlim=(xc-9.5,xc+9.5),ylim=(yc+9.5,yc-9.5))
        ax.axis('off')
        fs.note(f,l+.098,.165,'第 %02d 段   /   %d 对'%(g,len(t)//2),11,fs.ink,True,ha='center')
    fs.note(f,.06,.109,'20 块投影位置的平均亮度为 221.2。整组平移到其余 14,399 个位置，最高 207.1。文字和图例也参与对照。',11,fs.ink)
    fs.note(f,.06,.064,'Phoenix International，GP-036 作业示意图局部亮度测量   ·   Geoscience Australia，2018，CC BY 4.0   ·   只检验图像来源，未确定原始回波质量。',9,fs.muted)
    fs.save(f,P86/'line')
if __name__=='__main__':make()
