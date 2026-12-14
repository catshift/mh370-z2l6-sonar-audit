"""Civil observatory records and measured timing controls."""
from energy import *
sys.path.insert(0,str(ROOT.parent))
from figstyle import *
def chart():
    d=usable(frames())
    f=start('16   /   民用水声档案','澳大利亚 IMOS    •    2014 年 3 月 8 日 UTC',
      '方位相近的信号，在珀斯有对应的强峰吗？',
      '把 00:49:58、260.41° 这条记录按路程差投到珀斯峡谷。假设声源在 20,000 英尺参考弧上，两个方向取相同声速。',9.3)
    note(f,.068,.727,'珀斯峡谷两台记录仪      /      10–40 Hz 能量，较各段中位数高多少 dB',13,ink,True)
    a=axes(f,[.074,.505,.862,.174])
    for sn,color in [(3315,blue),(3376,teal)]:
        p=d[(d.sn==sn)&(d.t>=40*60)&(d.t<=55*60)]
        for seq,z in p.groupby('seq'):
            a.plot(z.t/60,z.local_main,color=color,lw=.83)
    row=pd.read_csv(ROOT/'transfer.csv').query("reported=='00:49:58' and rule=='same' and sn==3376").iloc[0]
    a.axvspan(row.low/60,row.high/60,color=amber,alpha=.42,zorder=-1)
    a.scatter(row.peak/60,row.db,color=rust,zorder=4)
    a.set_ylim(-6.5,8.6);a.set_yticks([-6,-3,0,3,6])
    a.set_xlim(40,55);a.set_xticks(range(40,56,2),[f'00:{m:02}' for m in range(40,56,2)])
    for x,s,c in [(42.6,'间歇停录',muted),(47.55,'3315 号',blue),(53.8,'3376 号',teal)]:
        label(a,x,6.65,s,11,c,True,ha='center')
    label(a,51.8,5.2,'预计约 00:51:48',11,rust,True,ha='center')
    note(f,.074,.392,'已知的三个珀斯事件',13,ink,True)
    note(f,.555,.392,'两地配对检验     /     按分值排列',13,ink,True)
    a=axes(f,[.074,.16,.37,.18])
    for u,c in zip(CONTROLS,[blue,teal,rust]):
        v=d[(d.sn==3315)&((d.t-u).abs()<=12.5)]
        a.plot(v.t-u,v.local_main,lw=1.7,color=c)
    a.axvspan(-4,4,color=amber,alpha=.16,zorder=-1)
    a.set(xlim=(-12,12),ylim=(-6,23),xticks=[-12,-8,-4,0,4,8,12],yticks=[-5,0,5,10,15,20])
    for x,y,u,c in [(-11,15,'01:33:44',blue),(-10,19,'05:03:01',teal),(5.6,9,'05:18:13',rust)]:
        label(a,x,y,u,10.5,c,True)
    note(f,.259,.09,'相对报告时刻的秒数    /    纵轴同上',10.5,muted,ha='center')
    a=axes(f,[.555,.16,.38,.18])
    q=pd.read_csv(ROOT/'reference.csv.gz').query("source=='motion' and pair=='PV' and not variable and method=='matched'")
    ans=pd.read_csv(ROOT/'swaps.csv').query("source=='motion' and pair=='PV' and not variable and band=='main'").iloc[0]
    z=np.sort(q.main)
    a.scatter(np.arange(1,len(z)+1),z,color=teal,s=13)
    a.axhline(ans.score,color=rust,lw=1.4)
    a.set(xlim=(0,91),ylim=(0,15),xticks=[1,20,40,60,80,89],yticks=[0,3,6,9,12,15])
    label(a,3,11,'89 次同期错位中',11,muted)
    label(a,3,8.5,'80 次不低于本次 1.79 dB',12,rust,True)
    note(f,.746,.09,'每次取全部模型中最强的一对    /    两地取较弱峰',10.5,muted,ha='center')
    note(f,.074,.033,'上图检验一条已发表记录。右下图独立使用 16,200 个末段示例，珀斯与波特兰两地各取 1,493 m/s。两项都未显示异常。',10,muted)
    save(f,ROOT/'acoustic')
if __name__=='__main__':chart()
