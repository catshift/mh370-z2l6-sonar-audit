"""Plot the two public GA layers and *derived* original frame extents for the #2 positive control."""
from affine_check import *
from figures import start,note,save,label,teal,ink,muted,rust,chip,amber
from matplotlib.patches import Polygon
def poly(p,bounds):
    l,r,t,b=bounds
    u=np.array([l,r,r,l])-258;v=195-np.array([t,t,b,b])
    a=np.deg2rad(p.angle);s=np.deg2rad(p.shear)
    x=p.east+u*p.scale_x*np.cos(a)-v*p.scale_y*np.sin(a+s)
    y=p.north+u*p.scale_x*np.sin(a)+v*p.scale_y*np.cos(a+s)
    return np.column_stack((x,y))
def figure():
    q=pd.read_csv(HOME/'plate_refined.csv').query('hole==225 and omit=="all"')
    a=q.query('image=="A" and loose==1').iloc[0];b=q.query('image=="B"').iloc[0]
    point=controls().query('name.str.startswith("HH0009")').iloc[0]
    f=start('06   /   旧图定位复核','ATSB 2017   ·   图 34   /   2 号沉船','同一艘沉船旁，两幅图的亮斑相距约 450 米',
            '以海底周围纹理配准报告插图，在公开地理栅格上投影出原图边框。白框是推算范围，青色十字为 GA 登记点。',10.8)
    R=1450;xlim=(-1650,1250);ylim=(-1450,1450)
    with ExitStack() as st:
        z,e,n,step=square(phase1(st)[1],point.x,point.y,1900)
        r=opens(st,['Tow'])['Tow']
        for k,(item,name) in enumerate([(a,'多波束反向散射'),(b,'深拖侧扫')]):
            off=.056+k*.457
            note(f,off,.739,f'{item.image}    {name}',13,ink,True)
            ax=f.add_axes([off,.198,.411,.531])
            if k==0:
                ax.imshow(z,vmin=-50,vmax=-20,interpolation='nearest',cmap='viridis',
                          extent=(e[0]-.5*step,e[-1]+.5*step,n[-1]-.5*step,n[0]+.5*step))
            else:chip(ax,r,point.x,point.y,1700,0)
            ax.set_xlim(*xlim);ax.set_ylim(*ylim);ax.axis('off')
            hull=poly(item,(12,476,9,436) if k==0 else (22,487,9,436))
            for color,lw in [(ink,2.6),('white',1.15)]:
                ax.add_patch(Polygon(hull,closed=True,fill=False,edgecolor=color,lw=lw))
            ax.plot([a.east,b.east],[a.north,b.north],lw=2.4,color=ink)
            ax.plot([a.east,b.east],[a.north,b.north],lw=1.1,color='white')
            ax.plot(0,0,'+',ms=18,mew=4,color=ink);ax.plot(0,0,'+',ms=17,mew=2.4,color='#57ffed')
            ax.plot(a.east,a.north,'o',mfc='none',mec=ink,ms=15,mew=4)
            ax.plot(a.east,a.north,'o',mfc='none',mec='#ffbc45',ms=14,mew=2.)
            tx=item.east;ty=item.north
            ax.plot([tx,tx-80],[ty+90,ty+370],color='white',lw=1.35)
            label(ax,tx-80,ty+390,'亮斑 A' if k==0 else '亮斑 B',10,'white',True,ha='center',
                  bbox=dict(facecolor=ink,edgecolor='none',pad=2.5))
            ax.plot([-1480,-980],[-1210]*2,color='white',lw=2.2)
            label(ax,-960,-1210,'500 m',10,'white',True,va='center',bbox=dict(facecolor=ink,edgecolor='none',pad=2))
            note(f,off,.168,f'距登记点约 {item.radius:.0f} m    /    外围纹理相关 {item.train:.2f}',11,teal,True)
    note(f,.055,.114,'两图北向上，同一比例尺。橙圈是图 A 亮斑的推算位置。图 A 须允许较大剪切变形。不同图层、裁切或处理过程都有可能影响偏差。',10,muted)
    note(f,.055,.079,'两幅图都属于已知沉船的复核。没有据此在其他海域平移坐标或推断飞机位置。',10,rust,True)
    note(f,.055,.045,'Derived from Geoscience Australia Phase 1 and Phase 2, Governments of Australia, Malaysia and the People’s Republic of China, CC BY 4.0.',9,muted)
    save(f,HOME/'plate_offset')
if __name__=='__main__':figure()
