from analysis import *
from PIL import Image
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch,Rectangle
from matplotlib.path import Path as MP
from shapely.geometry.polygon import orient
from scipy.ndimage import distance_transform_edt
A=geo(get('atsb-2014-2017-all-coverage')[0]).intersection(box(-36.5,-32.5))
B=unary_union([geo(f) for f in get('oi-2018-coverage-traced') if f['properties']['kind']=='covered']).intersection(box(-36.5,-32.5))
U=A.union(B)
L=line()
strip=L.buffer(46.3).intersection(box(-36,-33))
raw=strip.difference(U)
gaps=strip.difference(U.buffer(2))
target=parts(gaps)[0]
zoom=box(-35.1,-34.6,92.25,92.95)
rows=[]
for d in [0,1,2,2.5,3,4]:
 remain=strip.difference(U.buffer(d)) if d else raw
 rows.append([d,remain.area,parts(remain)[0].area if remain.area else 0,remain.intersection(zoom).area])
print('Margins',rows)
write('margins','expand_km remaining_km2 largest_km2 detail_km2',rows)
rows=[]
for ft in (40000,20000,10000,0):
 for o in (0,-30,-60):
  curve=LineString([xy(arc(z,ft,o),z) for z in np.linspace(-36,-33,301)])
  rows.append([ft,o,target.distance(curve),curve.distance(L)])
print('separation',rows)
write('distance','final_ft bto_shift_us min_separation_km min_arc_shift_km',rows)
features=[]
def add(item,descr):
 features.append(dict(type='Feature',properties=dict(description=descr,area_km2=round(item.area,3),source='Computed from Ashton et al. and lilani-dk/mh370-open-search-map, GA and Malaysia, CC BY 4.0'),geometry=mapping(transform(ll,item))))
add(L,'40,000 ft reference only')
for i,p in enumerate(parts(gaps)):add(p,'Map difference after 2 km expansion, not a wreck site, #'+str(i+1))
Path('check.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=features)),encoding='utf8')
# AIS is optional and is never part of the coverage mask.
if Path('caption-tracks.geojson').exists():
 for f in get('caption-tracks'):
  if f['properties']['ship']=='TAN SUO YI HAO': continue
  t=geo(f)
  print(f['properties']['what'], 'min distance (km) from reported samples, then segments:',float(np.min(sh.distance(sh.points(sh.get_coordinates(t)),target))),target.distance(t))
# Validate directly against the GA WMS deep-tow outline, only in this window.
im=np.asarray(Image.open('ga0.png'))[:,:,3]
lon=np.linspace(92.25,92.95,1280,endpoint=False)+.35/1280
lat=np.linspace(-34.6,-35.1,1110,endpoint=False)-.25/1110
pixels=sh.contains_xy(transform(ll,target),lon[None,:],lat[:,None])
print('deep tow outline to patch km',distance_transform_edt(im<48,sampling=(55.47/1110,64/1280))[pixels].min(),pixels.sum())
font=Path('C:/Windows/Fonts/msyh.ttc')
bold=Path('C:/Windows/Fonts/msyhbd.ttc')
def fp(size,b=False):return FontProperties(fname=(bold if b else font),size=size)
ink='#112f43'; grey='#426176'; bg='#f6f8f9'; green='#147a75'; copper='#b54822'
fig=plt.figure(figsize=(14,8.6),facecolor=bg)
def label(x,y,s,size=11,c=ink,b=False):
 fig.text(x,y,s,ha='left',va='center',color=c,fontproperties=fp(size,b))
label(.052,.945,'MH370    /    南印度洋',13,green,True)
label(.848,.945,'2026 年 12 月 12 日',10,grey)
label(.05,.878,'第七弧附近，旧搜索图上还剩哪些空白？',24,ink,True)
label(.052,.824,'用卫星通信时延重建参考弧，再对照 2014 至 2018 年的公开覆盖图。空白表示地图差异，无法证明水下漏搜。',12,grey)
def plotarea(ax,obj,fc,ec='none',width=.7,z=2):
 for part in parts(obj):
  if part.area<.003: continue
  q=orient(transform(ll,part),1)
  ph=MP.make_compound_path(*[MP(np.asarray(r.coords)) for r in [q.exterior,*q.interiors]])
  ax.add_patch(PathPatch(ph,facecolor=fc,edgecolor=ec,lw=width,zorder=z))
def base(ax,window,ticks,yticks):
 w,s,e,n=window
 ax.set_facecolor('#e7eef1')
 ax.set(xlim=(w,e),ylim=(s,n),aspect=1.21)
 ax.set_xticks(ticks,[f'{x:g}°E' for x in ticks]);ax.set_yticks(yticks,[f'{abs(y):g}°S' for y in yticks])
 ax.tick_params(labelsize=9,colors=grey,length=0,pad=6)
 ax.grid(True,ls=':',color=ink,lw=.55,alpha=.36,zorder=7);ax.set_axisbelow(False)
 for spine in ax.spines.values():spine.set_color('#afc5cb')
 clip=box(s-.02,n+.02,w-.02,e+.02)
 for poly,color in [(B,'#acdad3'),(A,'#739cbb'),(raw,'#ffcb76'),(gaps,'#bd431d')]:
  plotarea(ax,poly.intersection(clip),color,z=2 if poly is not gaps else 4)
 for ob,ls in [(strip.exterior,'--'),(L,'-')]:
  ax.plot(*transform(ll,ob).xy,ls=ls,color=ink,lw=1.35,zorder=5)
a=fig.add_axes([.063,.226,.436,.495]);b=fig.add_axes([.568,.226,.39,.495])
base(a,(90.7,-36.25,96.15,-32.75),[91,92,93,94,95,96],[-33,-34,-35,-36])
base(b,(92.25,-35.1,92.95,-34.6),np.arange(92.3,92.94,.2),[-34.7,-34.8,-34.9,-35])
a.add_patch(Rectangle((92.25,-35.1),.7,.5,fill=False,ec=copper,lw=1.6,zorder=9))
a.text(91.0,-34.86,'右图范围',fontproperties=fp(11,True),color=copper,zorder=10)
a.plot([91.94,92.25],[-34.82,-34.82],color=copper,zorder=9)
a.text(94.5,-35.72,'第七弧',fontproperties=fp(11,True),color=ink,ha='center')
a.annotate('',(93.04,-34.91),(94.45,-35.63),arrowprops={'arrowstyle':'->','color':ink,'lw':1.1},zorder=8)
b.text(92.282,-34.675,'2018 年图示范围',fontproperties=fp(11,True),color=ink,zorder=10)
b.text(92.86,-35.035,'2014 至 2017 年图示范围',fontproperties=fp(11,True),ha='right',color=ink,zorder=10)
b.annotate('约 41 km²', (92.422,-34.928),(92.35,-34.82),ha='center',fontproperties=fp(12,True),color=copper,arrowprops=dict(arrowstyle='->',color=copper,lw=1.4),zorder=11)
for ax,x,y,n in [(a,95.05,-36.12,50),(b,92.285,-35.065,5)]:
 x2=geod.fwd(x,y,90,n*1000)[0]
 ax.plot([x,x2],[y,y],color=ink,lw=2,zorder=9)
 ax.annotate(f'{n} km',(x,y),xytext=(0,5),textcoords='offset points',fontsize=9,color=ink,zorder=9)
label(.065,.752,'01   参考弧两侧各 25 海里，南纬 33° 至 36°',12,ink,True)
label(.568,.752,'02   放大西北侧接缝，边界各向外扩 2 公里',12,ink,True)
for x,c,s in [(.055,'#739cbb','2014 至 2017 年'),(.246,'#acdad3','2018 年'),(.38,'#ffcb76','原始图面空白'),(.56,'#bd431d','扩边后仍空白'),(.738,ink,'实线为参考弧，虚线为分析边界')]:
 fig.add_artist(Rectangle((x,.149),.013,.017,color=c,transform=fig.transFigure)); label(x+.02,.158,s,10)
label(.055,.094,'边界各扩 2 公里后，整条带内的空白从约 655 km² 降至 47 km²。扩至 3 公里后仅剩约 0.3 km²。',11,ink,True)
label(.055,.046,'数据来自 Ashton 等、澳大利亚地球科学局、马来西亚交通部及 F. Lilani 的 MH370 Open Search Map（CC BY 4.0）。未扣除 2025 年以来的搜索。',9,grey)
fig.savefig('map.png',dpi=180)

