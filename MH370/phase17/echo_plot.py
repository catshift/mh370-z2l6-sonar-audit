"""Visualize the optimistic Portland timing test against an empirical control set."""
from pathlib import Path
import sys,numpy as np,pandas as pd
D=Path(__file__).resolve().parent
E=D/'extended'
sys.path.insert(0,str(D.parent))
from figstyle import *
def plot():
    v=pd.read_csv(E/'portland_peak.csv')
    d=pd.read_csv(E/'diverted_controls.csv')
    f=start('17   /   水声复核','北段条件解    •    波特兰 3275 与珀斯 3376    •    UTC',
            '一个突出的声音，能在第二处得到确认吗？',
            '北段放宽条件后，00:40:34 的方位与到时可以和部分示例吻合。波特兰也有峰值，但假设中的直达路径穿过大陆。',8.1)
    ax=axes(f,[.10,.253,.365,.411])
    ax.plot(v.t-4020.,v.local_main,color=teal,lw=2.1)
    j=v.local_main.idxmax()
    x=v.t[j]-4020.;y=v.local_main[j]
    ax.scatter([x],[y],s=45,c=rust,zorder=5)
    ax.axhline(0,color=muted,lw=.8)
    ax.set_xlim(30,64);ax.set_xticks([30,40,50,60],['01:07:30','40','50','01:08:00'])
    ax.set_ylim(-5,14);ax.set_yticks([-4,0,4,8,12])
    label(ax,x+1.4,y+.35,f'{y:.2f} dB',11,rust,True,va='center')
    note(f,.07,.726,'波特兰    /    相对本段中位数的能量变化',13,ink,True)
    note(f,.103,.177,'每 0.5 秒一个 2 秒窗，频带 10–40 Hz。',10.8,muted)
    ax=axes(f,[.579,.253,.352,.411])
    a=d.iloc[1:].weak.to_numpy()
    vals=np.sort(a)
    ax.scatter(np.arange(1,len(a)+1),vals,c=[teal if t<d.weak.iloc[0] else rust for t in vals],s=17)
    ax.axhline(d.weak.iloc[0],color=rust,lw=1.45,ls='--')
    ax.set_ylim(0,max(9,vals[-1]+.8));ax.set_xlim(0,93);ax.set_xticks([1,20,40,60,80,91])
    label(ax,3,d.weak.iloc[0]+.34,'本组上限  %.2f dB'%d.weak.iloc[0],11,rust,True)
    note(f,.547,.726,'两地较弱端    /    91 次整组错时检验',13,ink,True)
    note(f,.579,.177,'按峰值从低到高排列，11 次达到或超过本组。',10.8,muted)
    note(f,.072,.088,'右图在三档共同声速、两种路径读法中取较好结果，再对其他时段作相同选择。含穿陆直线和最小绕行估算，仅供压力测试。',10.8,muted)
    note(f,.072,.046,'来源为 IMOS 民用水听器记录。相对分贝不能直接比较声源能量。先看过峰值才改变条件，不能据此归属声源。',10.5,muted)
    save(f,D/'portland')
if __name__=='__main__':plot()
