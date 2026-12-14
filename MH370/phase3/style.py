import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle
from pathlib import Path
import os,numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
ink='#0c3046';sea='#036d72';clay='#b44724';grey='#415f6e';bg='#f5f8f8'
def font(n,b=False):return FontProperties(fname='C:/Windows/Fonts/msyh'+('bd' if b else '')+'.ttc',size=n)
def text(x,y,s,n=12,b=False,col=ink):
 plt.gcf().text(x,y,s,fontproperties=font(n,b),color=col,va='center')
def start(title,note):
 f=plt.figure(figsize=(14,9),facecolor=bg)
 text(.055,.945,'MH370    /    南印度洋调查     03',13,True,sea)
 text(.838,.945,'2026 年 12 月 12 日',10,False,grey)
 text(.053,.877,title,23,True)
 text(.055,.811,note,12,False,grey)
 return f
def save(f,key):
 f.savefig(key+'.png',dpi=165);f.savefig('preview_'+key+'.png',dpi=78)
if __name__=='__main__':
 from known import targets,square
 f=start('两处已知沉船，能靠局部对比度找出来吗？','白圈以西澳博物馆报告坐标为中心，半径 75 米。用 32 处同样大小的邻近区域做对照。两处沉船都没有进入对比度最高的 5%。')
 for i,(name,x,y) in enumerate(list(targets())[:2]):
  a,X,Y=square(x,y)
  X=(X-x)*111320*np.cos(np.deg2rad(y));Y=(Y-y)*111320
  ax=f.add_axes([.052+.465*i,.216,.422,.515])
  ax.imshow(a,extent=(X[0],X[-1],Y[-1],Y[0]),interpolation='nearest')
  ax.set_xlim(-550,550);ax.set_ylim(-550,550);ax.axis('off')
  ax.add_patch(Circle((0,0),75,ec='white',fc='none',lw=1.45))
  ax.text(-490,-425,'200 m',color='white',weight='bold',fontsize=10)
  ax.plot([-490,-290],[-464,-464],lw=2.1,c='white')
  text(.096+.465*i,.755,['IOS-001    /    木质帆船遗址','IOS-002    /    铁质帆船遗址'][i],13,True)
  text(.097+.465*i,.175,['对比度高于约 25% 的邻近区域','对比度高于约 78% 的邻近区域'][i],13,True,sea)
 text(.055,.102,'条带与交叉纹理来自多条测线的拼接。图中无法凭外形辨认船体。两处对照只检验了简单排序方法，无法估计飞机残骸的检出率。',11,False,grey)
 text(.055,.05,'底图为澳大利亚地球科学局发布的 MH370 Phase 2 展示图（CC BY 4.0），位置来自西澳博物馆第 322 号报告。',9,False,grey)
 save(f,'controls')
