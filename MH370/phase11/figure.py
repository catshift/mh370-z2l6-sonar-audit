from inputs import *
import sys
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def main():
    f=start('11   /   民航数据核验','2014 年 3 月 7 日    ·    UTC',
            '地磁改正在两段平飞中有帮助，对后段定位仍有限',
            '左图以实测运动反算风，与当天气象资料比较。右图仅替换前段航迹的起算条件，观察后段候选纬度是否改变。')
    note(f,.074,.727,'A    风矢量均方根差（节）',14,ink,True)
    ax=axes(f,[.082,.207,.34,.435],'y')
    a=pd.read_csv(ROOT/'wind_summary.csv')
    b=pd.read_csv(ROOT/'control_stats.csv')
    c=pd.read_csv(ROOT/'extra_stats.csv')
    modes=[('released',blue,'原航向'),('D14',teal,'加上 2014 磁偏角'),('opposite',rust,'反号对照')]
    for j,(mode,col,k) in enumerate(modes):
        values=[]
        for x,group,model in [(a,'cruise','era_log'),(b,'all','era_log'),(a,'cruise','ncep_log'),(b,'all','ncep_log')]:
            v=x[(x['set']==group)&(x['mode']==mode)&(x.unit=='fix')&(x.source==model)]
            values.append(v.vec_rms.iloc[0])
        values.append(c.query('pressure=="log" and levels=="filled" and mode==@mode').vec_rms.iloc[0])
        x=np.arange(5)+(j-1)*.22
        ax.bar(x,values,width=.19,color=col,zorder=2)
        for u,v in zip(x,values):
            if j==1:label(ax,u,v-.25,f'{v:.2f}',8,'white',True,ha='center',va='top',rotation=90)
        note(f,[.082,.173,.324][j],.673,'■   '+k,10,col,True)
    ax.set_xlim(-.52,4.52);ax.set_ylim(0,7.3)
    ax.set_xticks(np.arange(5),['MH370','CES5093','MH370','CES5093','MH370'],fontsize=9)
    for v,t in [(.5,'ERA5'),(2.5,'NCEP'),(4,'ERA5')]:
        label(ax,v,-1.02,t,10,muted,True,ha='center',clip_on=False)
    for v in [1.5,3.5]:ax.axvline(v,color=fog)
    label(ax,4,6.92,'爬升段',10,muted,ha='center')
    note(f,.511,.727,'B    允许后段改变飞行方向，结果更敏感',14,ink,True)
    ax=axes(f,[.544,.207,.386,.435],'both')
    d=pd.read_csv(ROOT/'link_profiles.csv.gz')
    for j,(key,k,col) in enumerate([('base','原航法',blue),('angle1','可改向',teal),('both1','改向并变速',rust)]):
        q=d[d.family==key].copy()
        x=q.groupby('south').relative.agg(['min','max','median'])
        ax.fill_between(x.index,x['min'],x['max'],color=col,alpha=.19)
        ax.plot(x.index,x['median'],lw=1.8,color=col,ls=['-','-','--'][j])
        note(f,[.543,.643,.747][j],.673,'■   '+k,10,col,True)
    ax.set_xlim(28.5,40);ax.set_ylim(-.12,8)
    ax.set_xticks([29,31,33,35,37,39])
    label(ax,34.2,6.1,'37.5°–38°S',11,blue,True,ha='center')
    label(ax,33.2,3.15,'34°–34.5°S',11,teal,True,ha='center')
    for x1,y1,x2,y2,col in [(34.2,5.94,37.69,.43,blue),(33.2,3.,34.14,.33,teal)]:
        ax.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='->',color=col,alpha=.65,lw=1.))
    label(ax,34.25,-1.03,'第七弧南纬（°）',10,muted,True,ha='center',clip_on=False)
    note(f,.076,.086,'前四组为近似平飞。最后一组补入 550、650 百帕。',10,muted)
    note(f,.510,.086,'纵轴为各方案相对最低分的增加值。线为中位数，带为 11 组范围。',10,muted)
    note(f,.055,.038,'资料    ATC-Caption-2025、ERA5、NCEP/NCAR、WMM2010、GA。不同模型允许的自由度不同，分差不表示位置概率。',10,muted)
    save(f,ROOT/'civil')
if __name__=='__main__':main()
