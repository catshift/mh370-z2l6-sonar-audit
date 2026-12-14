from boeing import *
from pathlib import Path
import sys
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def main():
    f=start('08   /   续航','条件预算     •     基于马方公布的波音性能表',
           '同一份燃油预算，对高速南飞方案更不利',
           '从 18:28:15 算至假设的 00:17:30，需约 5.82 小时。右图以全程平均消耗速度把燃油差额换算为分钟。',9.3)
    q=pd.read_csv(ROOT/'table4.csv')
    a=axes(f,[.077,.267,.365,.408],'both')
    b=axes(f,[.628,.267,.308,.408],'x')
    for j,(h,col) in enumerate([(300,amber),(350,teal),(400,blue)]):
        u=q[q.fl==h].sort_values('tas')
        a.plot(u.via_tas,u.hours,c=col,marker='o',ms=6,lw=2.2)
        note(f,.078+j*.131,.182,'●  FL'+str(h),10,col,True)
    a.axhline(HOURS,c=ink,lw=1.3,ls='--')
    label(a,.594,5.88,'5.82 小时',10,ink,True)
    a.set(xlim=(.52,.89),ylim=(4.28,6.98),xticks=[.55,.60,.65,.70,.75,.80,.85],yticks=[4.5,5.,5.5,6.,6.5])
    keys=['shift_ramp','high_base_full','shift_adjust_ramp','shift_both1_full','late_mix_adjust_ramp']
    data=pd.read_csv(ROOT/'fuel_routes.csv').pivot(index='case',columns='model',values='eq_min').loc[keys]
    y=np.arange(5)[::-1]
    b.axvline(0.,color=ink,lw=1.)
    b.set(xlim=(-55,42),ylim=(-.58,4.58),xticks=[-45,-30,-15,0,15,30],yticks=y)
    b.set_yticklabels(['38.85°S  高速大圆','高空，无改向¹','35.09°S  一次改向','34.00°S  改向变速¹','32.69°S  下降晚转'],fontproperties=font(10))
    for j,(name,col,marker,lab) in enumerate([('table',amber,'s','直接查表'),('standard',teal,'o','按表校准'),('mach2',blue,'^','回归校准')]):
        b.scatter(data[name],y,c=col,marker=marker,s=52,zorder=4,edgecolors='white',lw=.6)
        note(f,.559+j*.132,.182,('■ ','● ','▲ ')[j]+lab,10,col,True)
    for r,h in zip(data.to_dict('records'),y):
        v=[r[k] for k in ['table','standard','mach2']]
        b.plot([min(v),max(v)],[h,h],c=muted,lw=1,zorder=1)
    note(f,.07,.729,'01     马赫数与表列续航（小时）',12,ink,True)
    note(f,.518,.729,'02     负值代表短缺，正值代表剩余（分钟）',12,ink,True)
    note(f,.07,.105,'¹  两通电话均参与拟合。左图按真空速和标准大气换算马赫数。右图三种方法共享制造商资料，连线不代表误差范围。',10,muted)
    note(f,.07,.058,'等效分钟仅用来比较预算。风温、升降、早期余油和耗油模型均有误差，不能把换算结果当作真实熄火时间。',10,muted)
    save(f,ROOT/'fuel')
if __name__=='__main__':main()
