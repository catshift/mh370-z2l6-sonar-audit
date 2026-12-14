"""Create a visual review packet of the nominally high, stable two-layer scores."""
from overlay import *
from figures import start,note,save,label,teal,ink,muted,rust,chip,amber,Circle,plt
from PIL import Image
import io
def facts(q,st):
    sensors=opens(st)
    r=phase1(st)
    rows=[]
    for p in q.itertuples():
        info={k:getattr(p,k) for k in ['number','rank','x','y','min_score','min_wide_share','core',
              'auv_length_m','auv_width_m','tow_length_m','tow_width_m','auv_peak_cells','tow_peak_cells',
              'auv_blobs150','tow_blobs150','GA_m','GA_id','lilani_m','lilani_id','arc_0_nm','arc_20000_nm','arc_40000_nm','OI18_km']}
        info['id']='I%04d'%p.number
        info['rank']=int(p.rank)
        info.update(environment(r,p.x,p.y))
        info['peak_apart_m']=np.hypot(p.auv_east_m-p.tow_east_m,p.auv_north_m-p.tow_north_m)
        for k,g in sensors.items():
            a=window(g,p.x,p.y,500)
            i,j=np.mgrid[-100:101,-100:101]
            d=np.hypot(i,j)*5
            for radius in [75,250,500]:
                info[k+'_share'+str(radius)]=usable(a[d<=radius]).mean()
        for (tag,*_),d in zip(TARGETS,deltas(pd.DataFrame({'x':[p.x],'y':[p.y]}))[0]):
            info['km_'+tag]=d
        rows.append(info)
    a=pd.DataFrame(rows)
    return a[['id']+[k for k in a.columns if k!='id']]
def exports(a):
    a.to_csv(HOME/'review26.csv',index=False,float_format='%.7f')
    tag='http://www.opengis.net/kml/2.2'
    root=ET.Element('kml',xmlns=tag);doc=ET.SubElement(root,'Document')
    ET.SubElement(doc,'name').text='MH370 公开拼图复核 · 无已识别飞机残骸'
    ET.SubElement(doc,'description').text='Based on Geoscience Australia Phase 2. Governments of Australia, Malaysia and the People’s Republic of China (2018), CC BY 4.0. Analysis of review points.'
    geo=[]
    for p in a.itertuples():
        name=p.id+('   /   2 号沉船已知位置附近' if p.number==15 else '   /   成因未定')
        msg=f'公开 AUV 和深拖展示拼图的局部强点。指标排名 {p.rank}，最低比值 {p.min_score:.2f}，外围覆盖下限 {p.min_wide_share:.0%}。距 2 万英尺第七弧 {p.arc_20000_nm:.1f} 海里，1 km 内海底高差约 {p.relief_m:.0f} m。不可解释为物体种类或定位概率。'
        marker=ET.SubElement(doc,'Placemark')
        ET.SubElement(marker,'name').text=name
        ET.SubElement(marker,'description').text=msg
        ET.SubElement(ET.SubElement(marker,'Point'),'coordinates').text=f'{p.x:.7f},{p.y:.7f}'
        geo.append(dict(type='Feature',geometry=dict(type='Point',coordinates=[p.x,p.y]),
                        properties=dict(id=p.id,label=name,description=msg,rank=p.rank,score=p.min_score)))
    ET.indent(root)
    ET.ElementTree(root).write(HOME/'review26.kml',encoding='utf-8',xml_declaration=True)
    layer=dict(type='FeatureCollection',name='Sonar review examples, no claim of aircraft',attribution=doc.find('description').text,features=geo)
    (HOME/'review26.geojson').write_text(json.dumps(layer,ensure_ascii=False,indent=1),encoding='utf8')
def bathy(ax,r,p,R=1100):
    w,e,n,step=square(r[1],p.x,p.y,R+40)
    lo,hi=np.nanpercentile(w,[1.,99.])
    ax.imshow(w,extent=(e[0]-step/2,e[-1]+step/2,n[-1]-step/2,n[0]+step/2),
              vmin=lo,vmax=hi,cmap='viridis',interpolation='nearest')
    ax.set(xlim=(-R,R),ylim=(-R,R));ax.axis('off')
    ax.plot([-980,-480],[-924,-924],lw=2,color='white')
    label(ax,-436,-924,'500 m',8,'white',True,va='center',bbox=dict(facecolor=ink,edgecolor='none',pad=1.5))
    z,x,y,step=square(r[0],p.x,p.y,R+250)
    levels=np.arange(np.ceil(-np.nanmax(z)/50)*50,-np.nanmin(z),50.)
    if len(levels):ax.contour(x,y,-z,levels=levels,linewidths=.48,colors='white',alpha=.75)
def packets(a,st):
    root=HOME/'atlas'
    root.mkdir(exist_ok=True)
    ss=opens(st,['AUV','Tow'])
    r=phase1(st)
    for k in range(5):
        rows=a.iloc[k*6:k*6+6]
        if rows.empty:continue
        h=4.75+len(rows)*2.64
        f=plt.figure(figsize=(14,h),facecolor='#f6f8f7')
        def nt(x,d,value,*args,**kw):note(f,x,1-d/h,value,*args,**kw)
        nt(.055,.50,'MH370    /    第六轮 · 声呐图复核',13,teal,True)
        nt(.945,.50,f'图组 {k+1}    /    5     ·     北向上',11,muted,False,ha='right')
        nt(.053,1.20,'公开拼图中的重复强回波',21,ink,True)
        nt(.055,1.76,'青圈半径 75 m。前两列每幅宽 900 m，第三列宽 2.2 km，白线为间隔 50 m 的等深线。各图亮度单独拉伸。',11,muted)
        for j,t in enumerate(['AUV 侧扫','深拖侧扫','多波束背景','局部指标']):
            nt(.055+.194*j,2.30,t,11,teal,True)
        for i,p in enumerate(rows.itertuples()):
            top=2.56+2.64*i
            for j in range(3):
                ax=f.add_axes([.055+.194*j,1-(top+2.50)/h,2.50/14,2.50/h])
                if j==2:bathy(ax,r,p)
                else:chip(ax,ss[('AUV','Tow')[j]],p.x,p.y,450,100)
                for col,lw in [(ink,1.9),('#66ffef',.85)]:ax.add_patch(Circle((0,0),75,lw=lw,edgecolor=col,fill=False))
            xx=.636
            nt(xx,top+.20,f'{p.id}    /    第 {p.rank} 位',13,ink,True)
            nt(xx,top+.57,f'{-p.y:.4f}°S    {p.x:.4f}°E     ·     水深约 {p.depth_m:.0f} m',10.5,muted)
            nt(xx,top+.90,f'最低比值 {p.min_score:.2f}    ·    外环覆盖下限 {p.min_wide_share:.0%}',10.5,muted)
            nt(xx,top+1.22,f'1 km 内高差 {p.relief_m:.0f} m    ·    坡度 P90  {p.slope_p90:.1f}°',10.5,muted)
            nt(xx,top+1.55,f'分图最强点间距 {p.peak_apart_m:.0f} m    ·    第七弧 {p.arc_20000_nm:.1f} 海里',10.5,muted)
            text='2 号沉船登记位置附近' if p.number==15 else '旧扫描也曾标记附近亮斑' if p.lilani_m<100 else '仅为图像复核点，物体或地形成因未定'
            nt(xx,top+2.03,text,10.5,rust,True)
        nt(.055,h-1.48,'橙底表示此幅图没有可用值。分图最强点会与配对点不同。弧距采用 2 万英尺。比值高只代表局部强于周围可见区域。',10,muted)
        nt(.055,h-1.06,'每页的条目按算法分数排序。这些记录不意味着残骸，也不表明搜寻团队没有看过。',10,muted)
        nt(.055,h-.60,'Derived from Geoscience Australia Phase 1 and 2, Governments of Australia, Malaysia and the People’s Republic of China, CC BY 4.0.',9,muted)
        f.savefig(root/f'sheet{k+1}.jpg',dpi=138,pil_kwargs=dict(quality=95,subsampling=0))
        plt.close(f)
def main():
    p,q=get()
    with ExitStack() as st:
        a=facts(q,st)
        exports(a);packets(a,st)
    print(a[['id','rank','peak_apart_m','relief_m','mbes_rank','slope_p90']].head(9).round(2).to_string(index=False))
if __name__=='__main__':main()
