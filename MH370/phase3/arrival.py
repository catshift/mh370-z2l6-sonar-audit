from style import *
from drift import lats
def assess():
 rows=[]
 for scen in ['timing_fast','timing_proxy']:
  q=pd.read_csv(scen+'_particles.csv.gz')
  for lat,s in q.groupby('south'):
   t=s.first150
   rows.append([scen,lat,len(s),int((t<=508).sum()),int((s.last_day<508).sum()),*[int(t.between(508-w,508).sum()) for w in [30,60,90,120,180]],float(np.median(t[t<=508])) if (t<=508).any() else np.nan])
 d=pd.DataFrame(rows,columns=['scenario','south','released','ever','stopped','last30','last60','last90','last120','last180','median_hit_day'])
 print(d.to_string(index=False));d.to_csv('timing_comparison.csv',index=False)
 f=start('多早经过留尼汪岛，会改变对起点的判断','每一行从同一纬度释放 3,000 个粒子。横轴为首次进入岛中心 150 公里内的数量。末 90 天为敏感性试验，实际上岸日期未知。')
 for j,case in enumerate(['timing_fast','timing_proxy']):
  z=d[d.scenario==case]
  a=f.add_axes([.101+j*.472,.225,.366,.455],facecolor=bg)
  y=np.arange(len(z))
  a.barh(y,z.ever,color='#b3d6d6',height=.61)
  a.barh(y,z.last90,color=sea,height=.61)
  for i,(n,k) in enumerate(zip(z.ever,z.last90)):
   a.annotate(str(n),(n,i),textcoords='offset points',xytext=(5,0),color=ink,fontsize=10,va='center')
   a.annotate(str(k),(k,i),textcoords='offset points',xytext=(-3,0) if k>.08*z.ever.max() else (3,0),ha='right' if k>.08*z.ever.max() else 'left',color='white' if k>.08*z.ever.max() else sea,weight='bold',fontsize=9,va='center') if (n-k)>.12*z.ever.max() or k>.08*z.ever.max() else None
  a.set_yticks(y,[f'{s:g}°S' for s in lats],fontproperties=font(10,True))
  a.set_xlim(0,z.ever.max()*1.14);a.set_ylim(9.6,-.6);a.tick_params(length=0,pad=7,colors=grey,labelsize=9)
  a.set_axisbelow(True);a.grid(axis='x',color='#dfebeb')
  for sp in a.spines.values():sp.set_visible(False)
  text(.103+j*.472,.732,['风速的 3%，左偏 20°','风速的 1.2% 加 0.10 米/秒，左偏 20°'][j],12,True)
 text(.064,.145,'浅色条的全长为发现日前所有首次进入的数量，深色部分为其中首次进入发生在最后 90 天的数量。两图横轴刻度不同。',11,True)
 text(.064,.095,'进入附近海域不意味着搁浅。模拟未复原波浪场，也没有模拟海滩发现过程。',11,False,grey)
 text(.064,.048,'BRAN2020 海流与 NCEP/NCAR 近海面风。每个起点均独立抽样，释放时间为 2014 年 3 月 8 日 00 UTC。',9,False,grey)
 save(f,'arrival')
if __name__=='__main__':assess()
