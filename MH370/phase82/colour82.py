"""How much chart colour is retained by the entire spatial pattern? Descriptive shifts, not p-values."""
from axis82 import *
sys.path.insert(0,str(ROOT))
import figstyle as fs
def colour():
    # Retain all locations as one group. Do not assign a label to the pixels.
    p=pd.read_csv(P82/'held.csv').query('limit==.03')
    d=pd.read_csv(P82/'panels.csv').query('limit==.03')
    group=[]
    for name,f in [('groups',d),('pairs',p),('other',pairlist().query('limit==.03 and c<2'))]:
        s=f.s.to_numpy();c=f.c.to_numpy()
        x,y=inv(*plane(s,c));u,v=uv(x,y)
        r,g,b=[sample(z,u,v) for z in pic().transpose(2,0,1)]
        z=sample(frames()['purple'],u,v)
        a=pd.DataFrame(dict(group=name,s=s,c=c,block=f.block if name!='other' else 0,x=x,y=y,u=u,v=v,
             r=r,g=g,b=b,angle=np.rad2deg(np.arctan2(b-g,r-g)),score=z))
        print(a[['group','block','s','angle','score']].round(1).to_string(index=False))
        group.append(a)
    q=pd.concat(group)
    q.to_csv(P82/'colour.csv',index=False,float_format='%.7f')
    s=d.s.to_numpy();c=d.c.to_numpy()
    dx,dy=np.meshgrid(np.arange(-40,41)*.5,np.arange(-24,25)*.5)
    x,y=inv(*plane(s+dx.ravel()[:,None],c+dy.ravel()[:,None]))
    u,v=uv(x,y)
    z=sample(frames()['purple'],u,v)
    rows=pd.DataFrame(dict(ds=dx.ravel(),dc=dy.ravel(),weak=z.min(axis=1),mean=z.mean(axis=1),n=(z>=60).sum(axis=1)))
    rows.to_csv(P82/'move.csv',index=False,float_format='%.6f')
    print(rows.query('ds==0 and dc==0'),rows.nlargest(4,'mean'),rows.nlargest(4,'weak'))
    for g in [rows,rows[np.hypot(rows.ds,rows.dc)>=3],rows[(abs(rows.ds)>=3)&(rows.dc==0.)]]:
        print(len(g),(g.n==6).sum(),g.n.mean(),g['mean'].mean(),g['mean'].max(),g.weak.max())
    f=fs.start('77–82','ATSB 2017    /    图 73 配准检验','六段中点都落在 2017 年报告的紫红色标记上',
         '左图直接放大原报告的像素。右图将六段一起平移，记录仍达到颜色门槛的段数。选段时已参考过原图，不能作独立检验。',8.6)
    m=q[q.group=='groups']
    ax=f.add_axes([.05,.155,.405,.56])
    ax.imshow(pic()[300:358,890:947].astype('u1'),extent=(889.5,946.5,357.5,299.5),interpolation='nearest')
    for a in m.itertuples():
        ax.scatter(a.u,a.v,facecolor='none',edgecolor='white',lw=1.5,s=120)
        fs.label(ax,a.u-2.1,a.v-1.5,str(int(a.block)).zfill(2),11,'white',True,ha='right')
    ax.axis('off')
    fs.note(f,.075,.746,'报告图幅局部   /   每个像元约 1 km，北向上',12,fs.ink,True)
    fs.note(f,.511,.746,'同时命中的段数   /   圆圈为原位置',12,fs.ink,True)
    ax=f.add_axes([.51,.263,.435,.425])
    import matplotlib.colors as cl
    pal=cl.ListedColormap(['#ebf1f0','#ccdfdd','#99c9c2','#5aaba1','#2d8279','#155f5b','#0e383d'])
    im=ax.imshow(rows.n.to_numpy().reshape(dx.shape),extent=(-20.25,20.25,-12.25,12.25),cmap=pal,vmin=-.5,vmax=6.5,origin='lower',interpolation='nearest')
    ax.set_aspect('auto');ax.scatter(0,0,s=115,facecolor='none',edgecolor=fs.rust,lw=1.7)
    ax.tick_params(length=0,pad=6,labelcolor=fs.muted)
    ax.set_xlabel('沿弧偏移（km）',fontproperties=fs.font(10),color=fs.muted)
    ax.set_ylabel('横向偏移（km）',fontproperties=fs.font(10),color=fs.muted)
    for a in ax.spines.values():a.set_visible(False)
    bar=f.colorbar(im,cax=f.add_axes([.51,.154,.435,.022]),orientation='horizontal',ticks=range(7))
    bar.ax.tick_params(length=0,pad=4,labelsize=9,labelcolor=fs.muted);bar.outline.set_visible(False)
    fs.note(f,.055,.078,'图中 05、06 附近的色块相连。颜色表明附近有作业问题记录，无法精确判断设备故障与偏航，更无法量出受影响面积。',11,fs.ink)
    fs.note(f,.055,.039,'据 ATSB《The Operational Search for MH370》图 73 局部及 Geoscience Australia 等（2018）图层分析。',10,fs.muted)
    fs.save(f,P82/'register')
if __name__=='__main__':colour()
