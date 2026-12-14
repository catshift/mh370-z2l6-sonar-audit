'use strict';
const get=id=>document.getElementById(id), cv=get('plot'), ctx=cv.getContext('2d');
const buf=document.createElement('canvas'), raw=buf.getContext('2d',{willReadFrequently:true});
const zpad=i=>String(i).padStart(2,'0');
const coords=(x,y)=>Math.abs(y).toFixed(6)+'°S　'+x.toFixed(6)+'°E';
let g,f,pin,zoom=1,cx=0,cy=0,s,tx,ty,W,H,plain=false,ready=false,drag;
function button(el,text,action){
  const b=document.createElement('button'); b.type='button'; b.innerHTML=text;
  b.addEventListener('click',action); el.appendChild(b);return b;
}
function trace(rings){
  const p=new Path2D();
  for(const ring of rings){
    p.moveTo(...ring[0]);
    for(let j=1;j<ring.length;j++)p.lineTo(...ring[j]);
    p.closePath();
  }
  return p;
}
const band=()=>get('band').checked;
const mark=k=>(band()&&k.unit)||k;
function selectBlock(n,initial=null){
  g=lineData[n-1];ready=false;pin=null;zoom=1;cx=g.w/2;cy=g.h/2;
  g.features.forEach(k=>{k.outlines=k.paths.map(trace);if(k.unit)k.unit.outlines=k.unit.paths.map(trace)});
  get('sites').replaceChildren();
  for(const k of g.features){
    button(get('sites'),'<small>'+zpad(k.pair)+'</small>'+k.id,()=>{select(k);home()});
  }
  Array.from(get('blocks').children).forEach((u,i)=>u.setAttribute('aria-pressed',String(i+1===n)));
  const pages=['GP-040 局部','两张旧图未覆盖','GP-036','GP-036','GP-036，邻近图注','GP-036 及复核图 M04'];
  get('segment').innerHTML='<strong>第 '+zpad(n)+' 段　·　距北端约 '+Math.round(g.km)+' km</strong>'+
    '<p>中点　'+coords(g.x,g.y)+'<br>核心合计 '+g.area.toFixed(4)+' km²　/　'+g.features.length/2+' 对<br><span class="inside">带内 '+g.features.reduce((a,b)=>a+(b.unit?.area||0),0).toFixed(4)+' km²</span><br>测线依据　'+(g.direct?'当年图上直接可读':'跨图内插')+'<br>旧图对照　'+pages[n-1]+'</p>';
  const im=new Image(),target=g;
  im.onload=()=>{
    if(target!==g)return;
    buf.width=g.w; buf.height=g.h;raw.drawImage(im,0,0);ready=true;
    const size=k=>band()?(k.unit?.r||0):k.r;
    select(g.features.find(k=>k.id===initial)||g.features.reduce((l,r)=>size(l)>size(r)?l:r));home();
  };
  im.src='data:image/png;base64,'+g.png;
}
function select(k){
  f=k;get('focusname').textContent=k.id;
  Array.from(get('sites').children).forEach((u,i)=>u.setAttribute('aria-pressed',String(k===g.features[i])));
  const a=mark(k);
  get('circle').textContent=band()?(k.unit?'带内核心　/　保守内接圆心':'带内无像元　/　下列为整块数据'):'当前核心　/　保守内接圆心';
  get('info').innerHTML='<b>'+coords(a.x,a.y)+'</b>'+
   '<span>'+a.n.toLocaleString('en-US')+' 像元　/　'+a.area.toFixed(4)+' km²　/　半径 '+Math.round(a.r)+' m</span>'+
   '<span>原图行　'+k.row.join('–')+'　列　'+k.col.join('–')+'</span>'+
   '<span>第 '+zpad(k.pair)+' 对中点距计划线约 '+Math.abs(k.offset).toFixed(1)+' m</span>';
  pin=[Math.floor(a.xy[0]),Math.floor(a.xy[1])];read();render();
}
function read(){
  if(!pin||!ready)return;
  const [i,j]=pin,v=raw.getImageData(i,j,1,1).data[0];
  get('read').textContent='原值 '+v+'　·　行 '+(j+g.top)+'　列 '+(i+g.left)+'　·　'+coords(g.x0+(i+.5)*g.dx,g.y0+(j+.5)*g.dy);
}
function render(){
  if(!ready)return;
  W=cv.clientWidth;H=cv.clientHeight;
  const r=window.devicePixelRatio||1;
  cv.width=Math.round(W*r);cv.height=Math.round(H*r);
  s=Math.min(W/g.w,H/g.h)*zoom;
  const hx=Math.min(g.w/2,W/(s*2)),hy=Math.min(g.h/2,H/(s*2));
  cx=Math.max(hx,Math.min(g.w-hx,cx));cy=Math.max(hy,Math.min(g.h-hy,cy));
  tx=W/2-s*cx;ty=H/2-s*cy;
  ctx.setTransform(r*s,0,0,r*s,r*tx,r*ty);
  ctx.imageSmoothingEnabled=false;ctx.drawImage(buf,0,0);
  ctx.save();ctx.beginPath();ctx.rect(0,0,g.w,g.h);ctx.clip();
  if(!plain&&get('plan').checked){
    ctx.setLineDash([7/s,5/s]);ctx.beginPath();ctx.moveTo(...g.line[0]);g.line.slice(1).forEach(p=>ctx.lineTo(...p));
    ctx.strokeStyle='#092d37bb';ctx.lineWidth=4/s;ctx.stroke();ctx.strokeStyle='#47ffea';ctx.lineWidth=2/s;ctx.stroke();ctx.setLineDash([]);
  }
  if(!plain&&get('cores').checked){
    for(const k of g.features){
      ctx.fillStyle=k===f?'#ff742ab8':'#f3874c61';ctx.strokeStyle=k===f?'#ffd99c':'#df5927';
      ctx.lineWidth=(k===f?2:1)/s;
      for(const p of k.outlines){ctx.fill(p,'evenodd');ctx.stroke(p)}
    }
  }
  if(!plain&&band()){
    for(const k of g.features){
      if(!k.unit)continue;
      ctx.fillStyle=k===f?'#2478ddd9':'#3181cd99';ctx.strokeStyle='#123c81';ctx.lineWidth=1.1/s;
      for(const p of k.unit.outlines){ctx.fill(p,'evenodd');ctx.stroke(p)}
    }
    for(const line of g.limits){
      ctx.setLineDash([5/s,3/s]);ctx.beginPath();ctx.moveTo(...line[0]);line.slice(1).forEach(p=>ctx.lineTo(...p));
      ctx.strokeStyle='#ffffffb5';ctx.lineWidth=3/s;ctx.stroke();ctx.strokeStyle='#123c81';ctx.lineWidth=1.5/s;ctx.stroke();ctx.setLineDash([]);
    }
  }
  if(!plain&&(get('cores').checked||band())&&(!band()||f.unit)){
    const a=mark(f);
    ctx.beginPath();ctx.arc(...a.xy,a.r/g.mpp,0,2*Math.PI);ctx.strokeStyle=band()?'#f3f9ff':'#542b19';ctx.lineWidth=1.5/s;ctx.stroke();
  }
  if(pin&&!plain){
    const [i,j]=pin;ctx.beginPath();ctx.moveTo(i+.5-9/s,j+.5);ctx.lineTo(i+.5+9/s,j+.5);ctx.moveTo(i+.5,j+.5-9/s);ctx.lineTo(i+.5,j+.5+9/s);
    ctx.strokeStyle='#0a2033';ctx.lineWidth=3.4/s;ctx.stroke();ctx.strokeStyle='white';ctx.lineWidth=1.4/s;ctx.stroke();
  }
  ctx.restore();
  const m=[1000,500,250,200,100,50,25,10,5].find(v=>v*s/g.mpp<Math.min(118,W*.28))||5;
  get('bar').style.width=(m*s/g.mpp)+'px';get('units').textContent=m===1000?'1 km':m+' m';
  get('marker').textContent='第 '+zpad(g.block)+' 段　/　'+(plain?'仅原图':f.id)+'　·　'+zoom.toFixed(1)+'×';
}
function home(){zoom=1;cx=g.w/2;cy=g.h/2;render()}
function step(factor,x=W/2,y=H/2){
  if(!ready)return;
  const a=zoom;zoom=Math.min(8,Math.max(1,zoom*factor));
  cx+=(x-W/2)/s*(1-a/zoom);cy+=(y-H/2)/s*(1-a/zoom);render();
}
function local(e){const b=cv.getBoundingClientRect();return [e.clientX-b.left,e.clientY-b.top]}
function pick(x,y){
  const i=Math.floor((x-tx)/s),j=Math.floor((y-ty)/s);
  if(!ready||i<0||j<0||i>=g.w||j>=g.h)return;
  const k=g.features.find(p=>p.outlines.some(l=>raw.isPointInPath(l,i+.5,j+.5,'evenodd')));
  if(k)select(k);pin=[i,j];read();render();
}
cv.addEventListener('pointerdown',e=>{
  if(!ready||e.button!==0)return;
  cv.setPointerCapture(e.pointerId);drag={pt:local(e),cx,cy,move:false,id:e.pointerId};
});
cv.addEventListener('pointermove',e=>{
  if(!drag||drag.id!==e.pointerId)return;
  const [x,y]=local(e),dx=x-drag.pt[0],dy=y-drag.pt[1];
  if(Math.hypot(dx,dy)>3)drag.move=true;
  if(drag.move){cx=drag.cx-dx/s;cy=drag.cy-dy/s;render()}
});
cv.addEventListener('pointerup',e=>{
  if(drag&&drag.id===e.pointerId&&!drag.move)pick(...local(e));drag=null;
});
cv.addEventListener('pointercancel',()=>drag=null);
cv.addEventListener('dblclick',e=>step(2,...local(e)));
cv.addEventListener('keydown',e=>{
  if(!ready)return;
  if(['ArrowRight','ArrowLeft'].includes(e.key)){
    e.preventDefault();const a=g.features;select(a[(a.indexOf(f)+(e.key==='ArrowRight'?1:-1)+a.length)%a.length]);home();
  }
  if(e.key==='+'||e.key==='=')step(1.5);if(e.key==='-')step(1/1.5);if(e.key==='0')home();
});
get('less').onclick=()=>step(1/1.5);get('more').onclick=()=>step(1.5);get('reset').onclick=home;
get('locate').onclick=()=>{if(!ready)return;zoom=3.5;[cx,cy]=mark(f).xy;select(f)};
get('band').onchange=()=>{if(ready){if(zoom>1)[cx,cy]=mark(f).xy;select(f)}};
for(const id of ['cores','plan'])get(id).onchange=render;
get('plain').onclick=()=>{
  plain=!plain;get('plain').textContent=plain?'恢复标记':'仅看原图';
  get('plain').setAttribute('aria-pressed',String(plain));get('cores').disabled=plain;get('plan').disabled=plain;get('band').disabled=plain;render();
};
for(const k of lineData)button(get('blocks'),'<strong>'+zpad(k.block)+'　'+Math.abs(k.y).toFixed(3)+'°S</strong><span>'+k.features.length+' 块　·　'+k.area.toFixed(3)+' km²</span>',()=>selectBlock(k.block));
function openLocation(){
  const hash=location.hash.slice(1),full=hash.startsWith('full-'),id=full?hash.slice(5):hash;
  const rec=lineData.find(k=>k.features.some(p=>p.id===id));
  get('band').checked=!!rec&&!full;
  selectBlock(rec?.block||6,id);
}
openLocation();
window.addEventListener('hashchange',openLocation);
new ResizeObserver(()=>render()).observe(cv);
