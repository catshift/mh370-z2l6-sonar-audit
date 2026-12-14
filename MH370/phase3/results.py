from style import *
from drift import lats,angles
def check():
 d=pd.read_csv('buoy_test.csv')
 print(d.columns);res=[]
 for key,q in d.groupby(['type','days']):
  q2=q.dropna()
  for c in ['w0','w0.005','w0.01','w0.015','w0.02']:
   delta=q2[c].values-q2.static.values
   ratio=1-q2[c].median()/q2.static.median()
   ind=np.random.default_rng(508).integers(0,len(q2),(3000,len(q2)))
   boot=1-np.median(q2[c].values[ind],axis=1)/np.median(q2.static.values[ind],axis=1)
   res.append([*key,c,len(q),len(q2),q2.static.median(),q2[c].median(),(delta<0).mean(),ratio,*np.quantile(boot,[.025,.975])])
 r=pd.DataFrame(res,columns=['type','days','coefficient','initial_n','common_n','static_median','forecast_median','fraction_better','relative_reduction','boot025','boot975'])
 print(r[r.type=='free'].round(3).to_string(index=False));r.to_csv('validation.csv',index=False,float_format='%.5f')
def summary():
 sets=['main','replicate','diffuse','fine']
 a,b,c,d=[pd.read_csv(s+'.csv').set_index(['south','case']) for s in sets]
 m=(a+b)*.5
 m['seed_delta']=(a.near150-b.near150).abs()
 m['high_K']=c.near150;m['short_step']=d.near150
 m.to_csv('result.csv',float_format='%.6f')
 print(m.near150.unstack().round(4))
 for col in ['near100','near150','near250','recent150','high_K','short_step','early_discontinued']:
  print(col,{k:(list(q[q==q.max()].index) if q.max()>0 else []) for k,q in m[col].unstack().items()})
 print('dropout',m.early_discontinued.unstack().round(2).to_string())
 f=start('从哪里出发，模拟碎片能靠近留尼汪岛？','每格为 800 个模拟粒子中，508 天内曾进入岛中心 150 公里范围的比例。横轴改变风的影响，纵轴改变第七弧上的起点。')
 a=f.add_axes([.135,.228,.80,.478])
 p=m.near150.unstack()[list(angles)].to_numpy()*100
 from matplotlib.colors import LinearSegmentedColormap
 cm=LinearSegmentedColormap.from_list('ocean',['#e7f0f0','#9ed7cc','#3a9996','#006a71','#103950'])
 a.imshow(p,aspect='auto',cmap=cm,vmin=0,vmax=p.max())
 a.set_xticks(np.arange(6),['仅海流','顺风 1%','左偏 20° · 1%','左偏 20° · 2%','左偏 20° · 3%','右偏 20° · 2%'],fontproperties=font(10,True));a.xaxis.tick_top()
 a.set_yticks(np.arange(10),[f'{s:g}°S' for s in lats],fontproperties=font(11,True))
 a.tick_params(length=0,pad=10,colors=grey)
 for s in a.spines.values():s.set_visible(False)
 for i,j in np.ndindex(p.shape):
  a.text(j,i,('0' if p[i,j]==0 else f'{p[i,j]:.1f}%'),ha='center',va='center',fontsize=11,c='white' if p[i,j]>.52*p.max() else ink)
 for i in range(1,10):a.axhline(i-.5,color=bg,lw=1.5)
 for i in range(1,6):a.axvline(i-.5,color=bg,lw=1.5)
 text(.059,.159,'左偏与右偏均相对风吹去的方向。百分数表示附加漂移速度相对于 10 米高度风速的比例。',11,True)
 text(.059,.108,'颜色越深，进入邻域的粒子越多。进入邻域不等于在海滩搁浅，零次命中也不代表物理上不可能。表中数值不能当作坠机概率。',11,False,grey)
 text(.059,.052,'采用 BRAN2020 浅层海流与 NOAA NCEP/NCAR 近海面风，模拟 2014 年 3 月 8 日至 2015 年 7 月 29 日。',9,False,grey)
 save(f,'drift_map')
if __name__=='__main__':check();summary()
