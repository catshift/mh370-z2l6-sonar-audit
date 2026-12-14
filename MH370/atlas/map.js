"use strict";
(() => {
const $=name=>document.getElementById(name);
const points=study.points, P=new Map(points.map(p=>[p.id,p]));
const ctx=$("chart").getContext("2d"), mini=$("tile").getContext("2d");
const geo=d3.geoMercator().precision(.18), path=d3.geoPath(geo,ctx);
const presets={wide:[87.15,-38.94,96.12,-32.27],north:[91.48,-36.52,95.63,-32.98],south:[89.17,-37.84,93.25,-34.67]};
const marks=["B0006","B0011","B0025","B0070","B0007","B0106","weekB","A80","A83"];
const notes={
 B0006:"原拼图中一处较大的内部空白。周边坡度较大，宜核对原始测线与补测记录。邻近许多对照点也能匹配到模型。",
 B0001:"虽然四图中的空白较大，它落在 2018 年周报描图内。应检查后续作业资料。",
 B0011:"与 B0014 之间有一条狭窄的有图地带。应核对分条处理和拼接记录。",
 B0014:"与 B0011 相邻。两处的形状相关，不能算作两条独立线索。",
 B0025:"在南侧试验段几种历史范围下仍能看到的较宽空白。模型能否靠近这里对末段下降率特别敏感。",
 B0070:"沿弧两侧各 15 海里的试验段内，核查点中离最近有效原像素最远的一处。图像中的窄缝不等于没有扫描。",
 B0106:"与 B0092 成对，需核对条带间距和相邻测线的重叠。图像几何不足以判断船上实际覆盖。",
 B0086:"与 B0108 成对。约 100 米的净空指图中像素，不是目标尺寸。",
 B0007:"位置较偏。用早期航迹正推时，最近的示例仍较远。",
 weekB:"2018 周报与提案 B 线对齐后的近似中心。周报第 9、10 期之间出现变化。应核查制图版本和追加覆盖记录。",
 slashA10:"2024 年提案图 A 线的几何中点。它与周报接缝的对应弱于 B 线。",
 slashB10:"2024 年提案图 B 线的几何中点。黑色标记有宽度，配准也有误差。仅作查档索引。",
 A80:"既有研究引用的航迹比较位置，用作试算起点。未确认入水或残骸位置。",
 A83:"既有研究引用的另一航迹比较位置，用作试算起点。未确认入水或残骸位置。"
};
const titles={weekB:"周报 B 线",slashB10:"提案 B 中点",slashA10:"提案 A 中点",slope34:"坡地对照",B0006:"内部空白",B0025:"南侧空白",B0011:"相邻空白",B0014:"相邻空白",B0070:"窄缝",A80:"航迹对照",A83:"航迹对照"};
let selected=P.get("B0006"), W=0,H=0,center=[92,-35.5],scale=6000,view="wide",frame=0;
let labels=[],hits=[],start=null,pan=false,cut=null;
function schedule(){if(!frame)frame=requestAnimationFrame(()=>{frame=0;draw()})}
function image(url){const i=new Image();i.onload=schedule;i.onerror=()=>{$("explain").textContent="未能读取 "+url+"。请保留图集的完整目录结构。"};i.src=url;return i}
const relief=image("relief.jpg"),coverage=image("coverage.png");
const on=id=>$(id).checked;
const number=(x,n=2)=>x.toFixed(n);
const coord=(x,y,d=4)=>number(Math.abs(y),d)+"°"+(y<0?"S":"N")+"  /  "+number(Math.abs(x),d)+"°"+(x<0?"W":"E");
function project(){geo.center(center).scale(scale).translate([W/2,H/2]).clipExtent([[0,0],[W,H]])}
function active(name){
 view=name;
 document.querySelectorAll("[data-view]").forEach(b=>b.setAttribute("aria-pressed",String(name===b.dataset.view)));
}
function fit(name,auto=false){
 if(!W||!H)return;
 active(name);
 if(name==="near"){
   const span=study.tiles[selected.id]?2600:60000;
   center=[selected.x,selected.y];
   scale=Math.min(W,H)*6371008.8*Math.cos(selected.y*Math.PI/180)/span;
 }else{
   let [l,b,r,t]=presets[name];
   const merc=d3.geoMercator().scale(1).translate([0,0]);
   const a=merc([l,t]),z=merc([r,b]);
   center=merc.invert([(a[0]+z[0])/2,(a[1]+z[1])/2]);
   scale=Math.min((W-54)/(z[0]-a[0]),(H-61)/(z[1]-a[1]));
   if(!auto&&name==="north"){$("proposal").checked=true;$("refs").checked=true}
 }
 project();schedule();
}
function resize(){
 const a=$("chart").getBoundingClientRect();
 W=a.width;H=a.height;
 const d=Math.min(window.devicePixelRatio||1,2.5);
 $("chart").width=Math.round(W*d);$("chart").height=Math.round(H*d);ctx.setTransform(d,0,0,d,0,0);
 if(view)fit(view,true);else{project();schedule()}
}
function bound(p){return [Math.min(99.6,Math.max(83,p[0])),Math.min(-30.5,Math.max(-41.5,p[1]))]}
function zoom(mult,x=W/2,y=H/2){
 const anchor=geo.invert([x,y]);
 scale=Math.max(Math.min(W,H)*2.65,Math.min(3800000,scale*mult));
 project();
 const moved=geo(anchor);
 center=bound(geo.invert([W/2+moved[0]-x,H/2+moved[1]-y]));
 active("");project();schedule();
}
function raster(im,b,alpha=1,smooth=true){
 if(!im||!im.complete||!im.naturalWidth)return;
 const [x,y]=geo([b[0],b[3]]),[u,v]=geo([b[2],b[1]]);
 if(u<=0||v<=0||x>=W||y>=H)return;
 // Crop the source first for detail views, where projected global images can be huge.
 const l=Math.max(x,0),t=Math.max(y,0),r=Math.min(u,W),e=Math.min(v,H);
 const kx=im.naturalWidth/(u-x),ky=im.naturalHeight/(v-y);
 ctx.save();ctx.imageSmoothingEnabled=smooth;ctx.globalAlpha=alpha;
 ctx.drawImage(im,(l-x)*kx,(t-y)*ky,(r-l)*kx,(e-t)*ky,l,t,r-l,e-t);ctx.restore();
}
function feature(g,color,weight=1,dash=[],fill=""){
 ctx.save();ctx.beginPath();path(g);
 if(fill){ctx.fillStyle=fill;ctx.fill("evenodd")}
 ctx.setLineDash(dash);ctx.lineJoin="round";ctx.strokeStyle=color;ctx.lineWidth=weight;ctx.stroke();ctx.restore();
}
function write(txt,x,y,size=12,color="#eef9fa",align="left",block=true){
 ctx.font="500 "+size+"px 'Microsoft YaHei',sans-serif";ctx.textAlign=align;ctx.textBaseline="middle";
 const w=ctx.measureText(txt).width,l=x-(align==="right"?w:align==="center"?w/2:0);
 const a=[l-4,y-10,l+w+4,y+10];
 if(block&&(a[0]<1||a[1]<1||a[2]>W-1||a[3]>H-1||labels.some(b=>a[0]<b[2]&&a[2]>b[0]&&a[1]<b[3]&&a[3]>b[1])))return false;
 ctx.lineJoin="round";ctx.lineWidth=3.5;ctx.strokeStyle="#071d29e8";ctx.strokeText(txt,x,y);ctx.fillStyle=color;ctx.fillText(txt,x,y);
 labels.push(a);return true;
}
function grid(){
 const [l,t]=geo.invert([0,0]),[r,b]=geo.invert([W,H]);
 const diff=(r-l)*104/W;
 const step=[.002,.005,.01,.02,.05,.1,.2,.5,1,2,3,5,10].find(a=>a>=diff)||10;
 const n=step<.01?3:step<.1?2:step<1?1:0;
 ctx.save();ctx.strokeStyle="#e8f1f324";ctx.lineWidth=.75;ctx.beginPath();
 const guides=[];
 for(let j=Math.ceil(l/step);j<=Math.floor(r/step);j++){
    const a=j*step,x=geo([a,t])[0];ctx.moveTo(x,0);ctx.lineTo(x,H);guides.push([a.toFixed(n)+"°E",x,14,11,"#d4e6ed","center"]);
 }
 for(let j=Math.ceil(b/step);j<=Math.floor(t/step);j++){
    const a=j*step,y=geo([l,a])[1];ctx.moveTo(0,y);ctx.lineTo(W,y);guides.push([(-a).toFixed(n)+"°S",8,y,11,"#d4e6ed","left"]);
 }
 ctx.stroke();ctx.restore();return guides;
}
function ruler(){
 const m=6371008.8*Math.cos(geo.invert([15,H-19])[1]*Math.PI/180)/scale;
 const raw=m*Math.min(W*.24,125),k=10**Math.floor(Math.log10(raw));
 const u=[5,2,1].find(i=>i*k<=raw)*k;
 const w=u/m;
 ctx.save();ctx.beginPath();ctx.strokeStyle="#f0f5fb";ctx.lineWidth=1.6;
 ctx.moveTo(16,H-23);ctx.lineTo(16,H-17);ctx.lineTo(16+w,H-17);ctx.lineTo(16+w,H-23);ctx.stroke();ctx.restore();
 write(u>=1000?(u/1000)+" km":u+" m",16,H-34,12,"#fff","left",false);
}
function clusters(data,color){
 ctx.fillStyle=color;
 for(const p of data){const [x,y]=geo(p);if(x>0&&x<W&&y>0&&y<H)ctx.fillRect(x-1.2,y-1.2,2.4,2.4)}
}
function dot(p,em=false){
 const [x,y]=geo([p.x,p.y]);if(x<0||x>W||y<0||y>H)return;
 hits.push({p,x,y});
 const r=em?5:3.65;
 ctx.save();ctx.lineWidth=1.35;ctx.strokeStyle="#122a39";ctx.fillStyle=p.clear?"#ffe497":"#e1c8ff";
 ctx.beginPath();
 if(p.clear)ctx.arc(x,y,r,0,2*Math.PI);
 else{ctx.moveTo(x,y-r-1);ctx.lineTo(x+r+1,y);ctx.lineTo(x,y+r+1);ctx.lineTo(x-r-1,y);ctx.closePath()}
 ctx.fill();ctx.stroke();
 if(em){ctx.lineWidth=1.9;ctx.strokeStyle="#fff";ctx.beginPath();ctx.arc(x,y,10,0,2*Math.PI);ctx.stroke()}
 ctx.restore();
}
function tag(p,main=false){
 const [x,y]=geo([p.x,p.y]);
 if(x<0||x>W||y<0||y>H)return;
 for(const [dx,dy,side] of [[13,-11,"left"],[-13,-11,"right"],[13,13,"left"],[-13,13,"right"]]){
  if(write(p.id,x+dx,y+dy,main?14:12,main?"#fff":"#f5f4dc",side))break;
 }
}
function draw(){
 ctx.clearRect(0,0,W,H);project();hits=[];
 labels=[[0,0,58,43],[W-75,0,W,124],[0,H-58,155,H],[W-159,H-38,W,H]];
 raster(relief,study.ocean);
 const tile=study.tiles[selected.id],detail=tile&&scale>115000&&on("cover");
 if(on("cover"))raster(coverage,study.cover,.47);
 if(on("trace"))feature(study.trace,"#92b7ea",1.2,[],"#5389d04c");
 if(on("blue"))feature(study.blue,"#8cd4ff",1.9,[6,5]);
 if(on("proposal")){
  for(const key of ["NW","SE"])feature(study[key],"#ffbf62",1.65,[],"#ffbf6216");
  for(const key of ["slashA","slashB"])feature(study[key],"#ff906e",3);
 }
 if(detail&&cut&&cut.naturalWidth)raster(cut,tile.box,1,false);
 const guides=grid();
 if(on("ga"))feature(study.ga,"#f6edcb",1.9);
 if(on("alt"))feature(study[$("h").value],"#ffad8b",2.2,[7,4]);
 if(on("slower"))clusters(study.slower,"#ff8f98c2");
 if(on("faster"))clusters(study.faster,"#97f2ffc7");
 if(tile&&scale>42500)feature(study.outline[selected.id],"#ffe497",1.15,[],"#f0c66713");
 const visible=points.filter(p=>p.id!==selected.id&&(p.clear?on("gaps"):on("refs")));
 for(const p of visible)dot(p);
 dot(selected,true);tag(selected,true);
 if(on("proposal")&&scale>14500){
  for(const key of ["slashA","slashB"]){const [x,y]=geo(study[key].coordinates[0]);write(key.slice(-1),x+3,y-14,13,"#ffc58d")}
 }
 for(const p of visible.filter(p=>marks.includes(p.id)))tag(p);
 if(scale>10500)for(const p of visible.filter(p=>!marks.includes(p.id)))tag(p);
 guides.forEach(args=>write(...args));ruler();
 $("legend").textContent=detail?"声呐局部 · 蓝黑处缺图":"NOAA · ETOPO 2022";
 const a=[];
 if(on("faster"))a.push("青点取 784 个下降率不减且在旧资料空白内的算例，其中没有一个在四向各移 1 公里后都保留。");
 if(on("slower"))a.push("粉点取 1,185 个四向平移后仍在空白内的算例，全都依赖高空、减半和第二次误差下限。");
 $("explain").textContent=a.length?a.join("")+"这些点来自不同筛法，重叠和点数均不代表概率。":"底色为海底地形。大图按约 250 米合并像素，不能分辨所有小块空白。示意图边界误差可达数公里。白环始终标出当前选点。";
}
function showTile(p){
 const a=study.tiles[p.id];
 $("cutout").hidden=!a;
 cut=null;mini.clearRect(0,0,401,401);
 if(!a)return;
 $("sensor").textContent=a.names.join(" / ")+" · 约 "+(a.m/1000).toFixed(2)+" km 见方 · 蓝黑处缺图";
 const i=new Image();
 i.onload=()=>{
  if(selected!==p)return;
  cut=i;mini.drawImage(i,0,0);
  mini.strokeStyle="#ffe598";mini.lineWidth=2;mini.beginPath();
  for(const z of [-1,1]){
   mini.moveTo(200.5+z*9,200.5);mini.lineTo(200.5+z*23,200.5);
   mini.moveTo(200.5,200.5+z*9);mini.lineTo(200.5,200.5+z*23);
  }
  mini.stroke();
  const dist=a.m>3000?500:250;
  mini.lineWidth=3;mini.strokeStyle="#fff";mini.beginPath();mini.moveTo(20,378);mini.lineTo(20+401*dist/a.m,378);mini.stroke();
  mini.font="500 17px sans-serif";mini.fillStyle="#fff";mini.strokeStyle="#102432";mini.strokeText(dist+" m",20,369);mini.fillText(dist+" m",20,369);
  schedule();
 };
 i.src="snips/"+p.id+".png";
}
function choose(id,stay=false){
 const p=P.get(id);if(!p)return;
 selected=p;$("site").value=id;
 $("flag").textContent=p.clear?"声呐图斑 / 资料复核":"比较位置 / 几何参考";
 $("coord").textContent=coord(p.x,p.y,p.id==="weekB"?2:4);
 $("comment").textContent=notes[p.id]||(p.clear?"这里的中心取自公开影像空白。需要有效覆盖与补测记录才能判断是否漏扫。":"用于检查地图或模型的参考点，未见独立证据指认目标。");
 $("fact").replaceChildren();
 if(p.clear)for(const [key,val] of [["最近有效像素",p.clear.toFixed(1)+" m"],["图像空白面积",p.km2.toFixed(3)+" km²"],["地形水深",p.depth?p.depth+" m":"未取值"],["坡度第 90 百分位",p.slope!=null?p.slope+"°":"未取值"]]){
  const d=document.createElement("div"),v=document.createElement("strong");v.textContent=val;d.append(key,v);$("fact").append(d);
 }
 $("bars").replaceChildren();
 const high=Math.max(1,p.near,p.fast,p.six);
 for(const [name,val] of [["三种延续",p.near],["去掉下降减慢",p.fast],["再限高 6,096 m",p.six]]){
   const d=document.createElement("div");d.className="bar";
   const a=document.createElement("span"),b=document.createElement("span"),c=document.createElement("em"),e=document.createElement("b");
   a.textContent=name;c.style.width=100*val/high+"%";b.append(c);e.textContent=val.toFixed(2);
   d.append(a,b,e);$("bars").append(d);
 }
 $("angle").textContent="另作局部反推，"+(p.direct?"不额外转向即可相容。":p.turn!==null?"00:11 偏南时，所试最小转向量为 "+p.turn+"°。":"直行网格没有通过。");
 showTile(p);
 if(view==="near")fit("near");
 else if(!stay){
    const [x,y]=geo([p.x,p.y]);
    if(x<20||x>W-20||y<20||y>H-20){center=[p.x,p.y];active("");project()}
 }
 schedule();
}
for(const id of [...marks,...points.map(p=>p.id).filter(k=>!marks.includes(k)).sort()]){
 const label=titles[id]||"";
 $("site").add(new Option(id+(label?" · "+label:""),id));
}
$("site").onchange=e=>choose(e.target.value);
for(const [id,di] of [["prev",-1],["next",1]])$(id).onclick=()=>{
 const m=$("site");m.selectedIndex=(m.selectedIndex+di+m.length)%m.length;choose(m.value)
};
document.querySelectorAll("[data-view]").forEach(b=>b.onclick=()=>fit(b.dataset.view));
document.querySelectorAll(".layers input").forEach(b=>b.onchange=schedule);
$("h").onchange=()=>{$("alt").checked=true;schedule()};
$("inc").onclick=()=>zoom(1.85);$("dec").onclick=()=>zoom(1/1.85);
$("open").onclick=()=>{if(!cut)return;$("diagtitle").textContent=selected.id+" · "+coord(selected.x,selected.y);$("expanded").getContext("2d").drawImage($("tile"),0,0);$("large").showModal()};
$("close").onclick=()=>$("large").close();
const cn=$("chart");
function xy(e){const b=cn.getBoundingClientRect();return [e.clientX-b.left,e.clientY-b.top]}
cn.onwheel=e=>{e.preventDefault();zoom(Math.exp(-Math.max(-140,Math.min(140,e.deltaY))*.0029),...xy(e))};
cn.onpointerdown=e=>{if(!e.isPrimary)return;cn.setPointerCapture(e.pointerId);const [x,y]=xy(e);start=[x,y,center,e.pointerId];pan=false};
cn.onpointermove=e=>{
 if(!e.isPrimary)return;
 const [x,y]=xy(e);
 $("cursor").textContent=coord(...geo.invert([x,y]),scale>15000?4:3);
 if(!start||start[3]!==e.pointerId)return;
 if(!pan&&Math.hypot(x-start[0],y-start[1])<4)return;
 pan=true;geo.center(start[2]);center=bound(geo.invert([W/2-x+start[0],H/2-y+start[1]]));active("");project();schedule();
};
cn.onpointerup=e=>{
 if(!start||start[3]!==e.pointerId)return;
 if(!pan){const [x,y]=xy(e);const next=hits.map(a=>[Math.hypot(a.x-x,a.y-y),a.p]).sort((a,b)=>a[0]-b[0]);
 if(next.length&&next[0][0]<(e.pointerType==="touch"?24:15))choose(next[0][1].id,true)}
 start=null;
};
cn.onpointercancel=()=>{start=null};
cn.ondblclick=e=>zoom(2,...xy(e));
resize();choose(P.has(location.hash.slice(1))?location.hash.slice(1):"B0006",true);
new ResizeObserver(resize).observe(cn);
})();
