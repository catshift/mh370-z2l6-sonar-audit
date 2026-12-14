"""Chart-graticule solution versus existing community trace, local azimuthal-equidistant axes."""
from site107 import *
sys.path.insert(0,str(ROOT))
import figstyle as fs
from matplotlib.patches import Rectangle
def run():
    obj=ar.json.loads((P/'outlines.geojson').read_text())
    g={f['properties']['id']:sh.transform(sh.geometry.shape(f['geometry']),lambda z:xy(*z.T)) for f in obj['features']}
    b=pd.read_csv(P/'controls.csv')
    places=xy(b.lon.values,b.lat.values)
    f=fs.start('107','2018 年二区   /   第 18 期周报','第二、第三名方格都在二区图框之外',
        '按原图经纬十字和外框重测，方格边缘距图区约 5.74 km。民间描图的边缘更近。图中坐标为相对 96.25°E、32°S 的公里数，北向上。',9.6)
    for k,(x,y,w,title) in enumerate([(10.,0.,103.,'二区全图与三个已知调查点'),(-40.,38.,32.,'西北边界附近放大')]):
        left=.078+.46*k
        ax=fs.axes(f,[left,.196,.386,.534],'both')
        ax.set(xlim=(x-w,x+w),ylim=(y-w,y+w));ax.set_aspect('equal')
        fs.note(f,left,.762,title,12,fs.ink,True)
        for j in sh.get_parts(g['U18']):
            ax.fill(*j.exterior.xy,facecolor='#d4e8e3',edgecolor=fs.teal,lw=2,zorder=1)
        for j in sh.get_parts(g['trace']):ax.plot(*j.exterior.xy,lw=1.25,ls='--',color=fs.blue,zorder=2)
        for q in ('SQ02','SQ03'):
            t=g[q+'_50m']
            for j in sh.get_parts(t):
                ax.fill(*j.exterior.xy,fc='#fee7d3',ec=fs.rust,lw=1.3,zorder=3)
            if k:fs.label(ax,t.centroid.x,t.centroid.y,q,10,fs.rust,True,ha='center',va='center',zorder=4)
        for (u,v),tag in zip(places,b.tag):
            if abs(u-x)>=w or abs(v-y)>=w:continue
            ax.scatter(u,v,marker='o',c=fs.ink,s=36,edgecolor='white',lw=1,zorder=4)
            xx,yy=(.065,.022) if not k and tag in ['P12','P13'] else (.04,-.075)
            fs.label(ax,u+xx*w,v+yy*w,tag,9,fs.ink,True)
        if not k:
            ax.add_patch(Rectangle((-72,6),64,64,fc='none',ec=fs.ink,ls=':',lw=1.3,zorder=5))
            fs.label(ax,4,23,'二区',12,fs.teal,True)
        else:
            fs.label(ax,-68,57,'候选方格',10,fs.rust,True)
            fs.label(ax,-23,23,'二区',11,fs.teal,True)
    fs.note(f,.077,.126,'实线    马方第 18 期原图',11,fs.teal,True)
    fs.note(f,.416,.126,'虚线    Lilani 描图',11,fs.blue,True)
    fs.note(f,.685,.126,'橙色    候选格反算边界',11,fs.rust,True)
    fs.note(f,.077,.061,'P12、P13、P14 是实地复查过的地质点。图框来自周报，无法确定每条潜器航迹。',10,fs.muted)
    fs.note(f,.922,.061,'马来西亚政府周报    /    2018 年 5 月 29 日',9,fs.muted,ha='right')
    fs.save(f,P/'site')
if __name__=='__main__':run()
