"""Six sections of the released Go Phoenix display. Only actual single-layer cores are tinted."""
from axis82 import *
sys.path.insert(0,str(ROOT))
import figstyle as fs
import shapely as sh,json
def make():
    s,c=lattice()
    z=image79()
    chart=m04()
    q=cv2.findContours(chart.astype('u1'),cv2.RETR_EXTERNAL,cv2.CHAIN_APPROX_NONE)[0][0][:,0]
    u,v=sc(*fit(3)[1](*q.T))
    d=pd.read_csv(P82/'panels.csv').query('limit==.03')
    p=pd.read_csv(P82/'held.csv').query('limit==.03')
    feats=json.loads((P82/'panels.geojson').read_text(encoding='utf8'))['features']
    f=fs.start('82','Go Phoenix    /    2014–2017 年公开声呐拼图',
        '同一条带上，六段声呐图像出现成对的单色区',
        '橙色标出每个 9 × 9 像元都等于 243、且无另一图层补足的核心。青线是 2022 年复核图中原有的设备故障标记。',10.6)
    # locator
    ax=f.add_axes([.065,.68,.87,.082])
    ax.plot([-11,49],[0,0],c=fs.fog,lw=3)
    for t in p.itertuples():
        ax.plot([t.s,t.s],[-.12,.12],lw=3,c=fs.rust)
    for t in d.itertuples():
        fs.label(ax,t.s,.24,str(t.block).zfill(2),11,fs.ink,True,ha='center')
    for x in range(-10,51,10):
        fs.label(ax,x,-.25,f'{x} km' if x==50 else str(x),10,fs.muted,ha='center',va='top')
    ax.set(xlim=(-11,50),ylim=(-.55,.68));ax.axis('off')
    pal='#ff8554'
    for t in d.itertuples():
        i=t.block-1
        l=.055+i%3*.305;b=.408-.290*(i//3)
        x0=round(t.s,2)
        if i==5:x0=45.55
        if i==1:x0=.52
        y0=round(t.c,2)
        dx,dy=2.25,1.31
        ax=f.add_axes([l,b,.28,.217])
        x1,x2=x0-dx,x0+dx;y1,y2=y0-dy,y0+dy
        mask=z[(c>y1)&(c<y2),:][:,(s>x1)&(s<x2)]
        ax.imshow(mask,cmap='gray',origin='lower',vmin=0,vmax=255,extent=(x1,x2,y1,y2),interpolation='antialiased')
        for h in feats:
            if h['properties']['block']!=t.block:continue
            for g in sh.get_parts(sh.geometry.shape(h['geometry'])):
                a,b0=sc(*sh.get_coordinates(g.exterior).T)
                ax.fill(a,b0,facecolor=pal,lw=0)
                for ring in g.interiors:
                    ax.fill(*sc(*sh.get_coordinates(ring).T),color='#f3f3f3',lw=0)
        if i==5:ax.plot(np.r_[u,u[0]],np.r_[v,v[0]],color='#00ffde',lw=1.6)
        if i==1:
            m=pd.read_csv(ROOT/'phase79'/'sites.csv').query("id=='B0006'").iloc[0]
            ax.scatter(m.s,m.c,marker='+',s=58,linewidths=1.5,c='white')
            fs.label(ax,m.s-.08,m.c-.03,'B0006',9,'white',ha='right',va='center')
        if i==0:
            ax.plot([x1+.19,x1+1.19],[y1+.12]*2,color='white',lw=2.1)
            fs.label(ax,x1+.17,y1+.2,'1 km',9,'white')
        fs.note(f,l,b+.239,f'{t.block:02}    {abs(t.y):.4f}°S  {t.x:.4f}°E',11,fs.ink,True)
        fs.note(f,l+.28,b+.239,f'{t.km2:.3f} km²',10,fs.rust,True,ha='right')
        ax.set_xlim(x1,x2);ax.set_ylim(y1,y2);ax.axis('off')
    fs.note(f,.055,.077,'各图同尺度，向右沿弧往东北，向上为弧外。图间省略了正常间隔。标注坐标为成对核心的平均中点，不能视为失事点。',11,fs.ink)
    fs.note(f,.055,.042,'据 Geoscience Australia 等（2018，CC BY 4.0）及复核图 3 绘制。颜色只反映发布图的纹理，需回查原始回波及验收记录。',10,fs.muted)
    fs.save(f,P82/'sequence')
if __name__=='__main__':make()
