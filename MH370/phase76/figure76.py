from pathlib import Path
import sys,numpy as np,pandas as pd
P76=Path(__file__).resolve().parent;C76=P76/'.cache'
ROOT=P76.parent
sys.path.insert(0,str(ROOT))
import figstyle as fs
def figure76():
    a=np.load(C76/'strip.npz')
    s,c,z=[a[k] for k in ('s','c','z')]
    b=pd.read_csv(P76/'cross.csv')
    r=pd.read_csv(P76/'rings.csv')
    f=fs.start('76','34.669225°S   /   93.558875°E','B0013 的空白沿陡坡逐渐变暗',
            '图上两道窄带可以用来试算照射方向。按图估计位置、假设航高 100 米时，从西北方向至中心的视线在三组地形上均畅通。',8.8)
    x=.055
    fs.note(f,x,.722,'沿弧展开的 Go Phoenix 图像',13,fs.ink,True)
    ax=f.add_axes([x,.214,.454,.47])
    ax.imshow(z,extent=(-3102.5,3102.5,-2502.5,2502.5),vmin=0,vmax=255,cmap='gray',origin='lower')
    ax.contour(s,c,z==0,levels=[.5],colors='#ff9a58',linewidths=.39)
    for v in [-550,1000]:
        ax.axhline(v,color='#59ffff',ls='--',lw=.92)
    ax.plot([0,0],[-1600,1600],lw=.72,color='white')
    ax.scatter(0,0,s=50,marker='+',c='white',lw=1.2)
    ax.plot([-2110,-1110],[-1320,-1320],color='white',lw=2)
    fs.label(ax,-2140,-1260,'1 km',9,'white')
    ax.set(xlim=(-2300,2300),ylim=(-1500,1500));ax.axis('off')
    fs.note(f,x,.178,'青虚线为估读的带中心，橙线圈出零值，白线对应右图剖面。',10,fs.muted)
    fs.note(f,.574,.722,'横向剖面    /    海拔，米',13,fs.ink,True)
    ax=fs.axes(f,[.58,.46,.365,.22])
    for label,color,lw in [('med',fs.amber,1.35),('GA',fs.blue,1.4),('masked',fs.teal,2.)]:
        g=b[b.layer==label]
        ax.plot(g.d,g.z,c=color,lw=lw)
    p=g.set_index('d').z
    ax.plot([-550,0],[p[-550]+100,p[0]+2],lw=1.3,ls='--',color=fs.rust)
    ax.scatter([-550,0],[p[-550]+100,p[0]+2],s=26,c=fs.rust,zorder=4)
    fs.label(ax,-510,p[-550]+93,'假定拖鱼',9,fs.rust)
    fs.label(ax,53,p[0]+20,'中心',9,fs.rust)
    ax.set(xlim=(-1200,1200),xticks=[-1000,-500,0,500,1000],yticks=[-4800,-4500,-4200],ylim=(-4950,-4000))
    fs.note(f,.58,.392,'西北  ←    跨弧距离（米）    →  东南',10,fs.muted)
    for l,label,col in [(.58,'GMRT 约 50 m',fs.teal),(.708,'GA 约 123 m',fs.blue),(.82,'GMRT 约 201 m',fs.amber)]:
        fs.note(f,l,.349,label,10,col,True)
    fs.note(f,.58,.283,'按距边缘由近至远，非零像素中位数为',11,fs.ink,True)
    for i,(tag,col) in enumerate([('B0013',fs.teal),('B0006',fs.muted)]):
        a=r[r.id==tag]
        fs.note(f,.58,.23-.044*i,tag,10,col,True)
        for j,q in enumerate(a.med):fs.note(f,.674+j*.063,.23-.044*i,f'{q:g}',11,col,True)
    fs.note(f,.055,.112,'由近到远为 0–8、8–20、20–50、50–100、100–200 米。视线畅通不能保证回波强度、有效距离或实际经过。',11,fs.ink)
    fs.note(f,.055,.056,'资料来自 Geoscience Australia 等（2017 / 2018）与 GMRT。本文重采样和标注，图像位置仅供研究。',10,fs.muted)
    fs.save(f,P76/'profile')
if __name__=='__main__':figure76()
