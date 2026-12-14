from sat import *
import sys
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def diagnostic():
    f=start('08   /   频偏校验','澳方专著第 5 章    ·    两张图的几何检验',
        '同一套卫星计算，哪种补偿参数更接近书中的曲线？',
        '固定机载补偿经度为 64.5°E。蓝色用标称高度 35,788.12 km，橙色按正文再加 422 km。横向比较只检验公开图形。',9.2)
    q=pd.read_csv(ROOT/'convention_sensitivity.csv').iloc[0]
    p=pd.read_csv(ROOT/'convention_midpoints.csv')
    note(f,.076,.714,'19:41   等值线对称轴相对正南的偏角',14,ink,True)
    a=axes(f,[.085,.33,.357,.315])
    a.axhline(0,ls=':',lw=1.4,c=muted)
    for val,c in [(q.nom_deg,blue),(q.plus_deg,rust)]:
        a.axhline(val,color=c,lw=1.5)
    a.plot(p.level,p['median'],'o',color=teal,ms=5)
    a.vlines(p.level,p.minimum,p.maximum,color=teal,lw=1)
    a.set(xlim=(0,21),ylim=(-.86,1.36),xticks=[1,5,10,15,20],yticks=[-.5,0,.5,1])
    label(a,.55,1.115,'标称高度推算  +0.852°',11,blue,True)
    label(a,.55,.52,'图上量得约  +0.821°',11,teal,True)
    label(a,.55,-.42,'加 422 km 推算  −0.537°',11,rust,True)
    note(f,.086,.25,'原图 5.7 的 20 级等值线，由外向内编号',11,muted)
    note(f,.548,.714,'18:40   另一幅图的频偏曲线误差',14,ink,True)
    p=pd.read_csv(ROOT/'convention_late.csv').query('early_kt==480 and alt==9.144')
    a=axes(f,[.553,.33,.376,.315])
    for dx,(h,t),col in zip([-.184,.184],p.groupby('H'),[blue,rust]):
        n=np.arange(3)+dx
        a.bar(n,t.rmse,width=.316,color=col)
        for x,y in zip(n,t.rmse):
            label(a,x,y+.032,f'{y:.2f}',11,col,True,ha='center')
    a.set(ylim=(0,1),xticks=np.arange(3),xticklabels=['250','450','500'],yticks=[0,.25,.5,.75,1])
    note(f,.553,.25,'图 5.6 的三种转向后地速（节）   ·   纵轴为均方根误差（Hz）',11,muted)
    note(f,.055,.15,'计算采用公开星历、WGS84 地球模型、三万英尺高度。右图取较晚转向，转向前按地速 480 节估算位置。',11,ink)
    note(f,.055,.095,'两种参数的误差都小于研究采用的 7 Hz 尺度。其它约定也会影响对称轴。图形检验无法确定实际机载设置。',11,muted)
    save(f,ROOT/'conventions')
if __name__=='__main__':diagnostic()
