#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "htslib/bgzf.h"
#include "htslib/kstring.h"

#include "ProgramMetadata.hpp"
#include "get_time.hpp"
#include "html.hpp"
#include "io.hpp"
#include "logger.hpp"

static const size_t MAX_PLOTTED = 1000;
static const int MAX_GROUPS = 7;
static const int64_t LONGEST_BINS = 2000, MAX_BINS = 100000;

static const char* PAGE_HEAD = R"HTML(<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="color-scheme" content="light">
<title>SynDiv</title>
<style>
:root{color-scheme:light;--page:#f9f9f9;--card:#fff;--ink:#191919;--ink2:#666;--grid:#e7e7e7;--axis:#c2c2c2;--line:rgba(11,11,11,.1);--hover:rgba(11,11,11,.045);
--c0:#257de0;--c1:#d9601c;--c2:#00957a;--c3:#b98000;--c4:#d6578e;--c5:#008a17;--c6:#6a4ce2;--c7:#dd3a3b;--cf:#707070}
*{box-sizing:border-box}
body{margin:0;padding:28px 32px 36px;background:var(--page);color:var(--ink);font:13px/1.45 system-ui,-apple-system,"Segoe UI",Helvetica,Arial,sans-serif}
main{max-width:1240px;margin:0 auto}
h1{margin:0;font-size:20px;font-weight:600;letter-spacing:-.01em}
h1+p{margin:1px 0 0;color:var(--ink2);font-size:15px}
h2{margin:0 0 4px;font-size:14px;font-weight:600}
.cap,.facts{color:var(--ink2);font-size:12px}
.cap{margin:0}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin-top:18px}
.kpi,.card{border-radius:10px;background:var(--card);box-shadow:0 0 0 1px var(--line)}
.kpi{padding:12px 16px}
.kpi span,.kpi small{display:block;color:var(--ink2);font-size:12px}
.kpi b{display:block;margin:2px 0;font-size:24px;font-weight:600;letter-spacing:-.01em}
.card{margin-top:16px;padding:16px 20px 18px}
.row{display:flex;flex-wrap:wrap;gap:0 16px}
.row>.card{flex:1 1 300px;min-width:0}
.head{display:flex;flex-wrap:wrap;align-items:center;gap:8px 16px}
.nav{display:inline-flex;max-width:100%;border-radius:7px;box-shadow:0 0 0 1px var(--line);overflow:hidden}
.nav button,.nav select{height:28px;border:0;background:var(--card);color:var(--ink);font:inherit;cursor:pointer}
.nav button{flex:none;width:30px;color:var(--ink2);font-size:10px}
.nav button:hover:not(:disabled){background:var(--hover);color:var(--ink)}
.nav button:disabled{opacity:.3;cursor:default}
.nav select{min-width:0;max-width:260px;padding:0 6px;border-left:1px solid var(--line);border-right:1px solid var(--line);font-weight:600}
.legend{display:flex;flex-wrap:wrap;gap:4px 18px;margin-left:auto;color:var(--ink2);font-size:12px}
.legend span{cursor:pointer}.legend .off{opacity:.35}
.legend i,#tip i{display:inline-block;width:14px;height:2px;margin-right:6px;border-radius:1px;vertical-align:middle;background:var(--c)}
svg{display:block;width:100%;margin:8px 0 4px;user-select:none;touch-action:none}
svg text{fill:var(--ink2);font-size:11px;font-variant-numeric:tabular-nums}
svg text.ttl{fill:var(--ink);font-size:12px;font-weight:600}
.grid{stroke:var(--grid)}.axis{stroke:var(--axis)}
.k0{--c:var(--c0)}.k1{--c:var(--c1)}.k2{--c:var(--c2)}.k3{--c:var(--c3)}.k4{--c:var(--c4)}.k5{--c:var(--c5)}.k6{--c:var(--c6)}.k7{--c:var(--c7)}.kf{--c:var(--cf)}
.ln{fill:none;stroke:var(--c);stroke-width:1.5;stroke-linejoin:round;stroke-linecap:round}
.ar{fill:var(--c);fill-opacity:.12}
.dot{fill:var(--c);stroke:var(--card);stroke-width:2}
.cross{stroke:var(--ink2)}
.brush{fill:var(--ink);fill-opacity:.08}
.nd{fill:var(--ink);fill-opacity:.05}.nd.key{stroke:var(--axis)}
.rg1{fill:var(--ink);fill-opacity:.09}.rg2{fill:var(--ink);fill-opacity:.04}
.pt{fill:var(--c)}
.bar{fill:var(--c0)}.bar.hi{fill-opacity:.7}
.tw{max-height:560px;overflow:auto;scrollbar-color:var(--axis) transparent}
table{width:100%;border-collapse:collapse;font-size:12.5px;font-variant-numeric:tabular-nums}
th{position:sticky;top:0;padding:6px 8px;border-bottom:1px solid var(--axis);background:var(--card);color:var(--ink2);font-weight:600;text-align:right;white-space:nowrap}
td{padding:5px 8px;border-bottom:1px solid var(--grid);text-align:right;white-space:nowrap}
th:first-child,td:first-child{text-align:left}
td:first-child{min-width:7em;white-space:normal;overflow-wrap:anywhere}
tr[data-i]{cursor:pointer}
tr[data-i]:hover{background:var(--hover)}
tr.on td{background:var(--hover);font-weight:600}
tr.other td{color:var(--ink2)}
.meter{display:inline-block;width:48px;height:4px;margin-right:8px;border-radius:2px;vertical-align:middle;background:var(--grid);overflow:hidden}
.meter i{display:block;height:100%;background:var(--c0)}
#tip{position:fixed;z-index:9;display:none;padding:8px 11px;border-radius:8px;background:var(--card);color:var(--ink);box-shadow:0 4px 16px rgba(0,0,0,.18),0 0 0 1px var(--line);font-size:12px;line-height:1.6;max-width:min(360px,calc(100vw - 16px));overflow-wrap:anywhere;pointer-events:none}
#tip b{font-size:13px;font-weight:600}
#tip span{color:var(--ink2)}
footer{margin-top:20px;color:var(--ink2);font-size:11.5px;line-height:1.6}
footer summary{width:max-content;cursor:pointer}
footer code{display:block;margin-top:2px;font-size:11px;word-break:break-all}
@media(max-width:600px){body{padding:16px 10px 24px}.card{padding:12px 12px 14px}}
</style></head><body><main>
<header><h1 id="ttl"></h1><p id="pfx"></p></header>
<div class="kpis" id="kpis"></div>
<section class="card" id="seq"><div class="head"><div class="nav"><button type="button" id="prev" title="Previous sequence">&#9664;</button><select id="pick" title="Sequence"></select><button type="button" id="next" title="Next sequence">&#9654;</button></div><span class="facts" id="facts"></span><div class="legend" id="leg"></div></div><svg id="sv"></svg><p class="cap" id="cap"></p></section>
<div class="row">
<section class="card"><h2>Reference by syntenic diversity</h2><p class="cap" id="hcap"></p><svg id="hist"></svg></section>
<section class="card ins"><h2>Insertions by number of carriers</h2><svg id="car"></svg></section>
<section class="card ins"><h2>Insertions by length (bp)</h2><svg id="lenh"></svg></section>
</div>
<section class="card"><h2>Sequences</h2><div class="tw"><table id="tab"></table></div></section>
<footer id="foot"></footer>
</main><div id="tip"></div>
<script>
)HTML";

static const char* PAGE_SCRIPT = R"HTML(
const $=id=>document.getElementById(id),NS='http://www.w3.org/2000/svg';
const SH=D.seq,A=D.all,G=D.ng,GP=D.groups.length,FST=GP+1,NA=(A.l-A.dl)/A.l;
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const int=n=>Math.round(n).toLocaleString('en-US');
const len=bp=>bp>=1e9?+(bp/1e9).toFixed(2)+' Gb':bp>=1e6?+(bp/1e6).toFixed(1)+' Mb':bp>=1e3?+(bp/1e3).toFixed(1)+' kb':bp+' bp';
const val=v=>v==null?'NA':v.toFixed(3);
const pct=x=>x==null?'NA':(100*x).toFixed(x>0&&x<.001?3:1)+'%';
const num=v=>String(+v.toFixed(4));
const cls=c=>G&&c===FST?'kf':'k'+c,key=c=>`<i class="${cls(c)}"></i>`,hidden=new Set();

function set(e,a){for(const k in a)e.setAttribute(k,a[k]);return e}
const el=(tag,a,p)=>p.appendChild(set(document.createElementNS(NS,tag),a));
function text(p,x,y,s,a){el('text',Object.assign({x,y},a),p).textContent=s}
function frame(svg,h){const W=svg.clientWidth||900;svg.replaceChildren();set(svg,{viewBox:`0 0 ${W} ${h}`,height:h});return W}
function scale(m,n){if(!(m>0))m=1;const r=m/n,p=10**Math.floor(Math.log10(r)),s=[1,2,2.5,5,10].map(k=>k*p).find(k=>k>=r*(1-1e-9));return [Math.ceil(m/s-1e-9)*s,s]}
function grid(svg,x0,x1,y0,y1,max,step,f){for(let i=0;i*step<=max*(1+1e-9);++i){const y=y0-(y0-y1)*i*step/max,s=f(i*step);if(s==='')continue;el('line',{x1:x0,x2:x1,y1:y,y2:y,class:i?'grid':'axis'},svg);text(svg,x0-6,y+3.5,s,{'text-anchor':'end'})}}
const tip=$('tip');
function show(ev,h){tip.innerHTML=h;tip.style.cssText='display:block;left:0;top:0';tip.style.left=Math.max(8,Math.min(innerWidth-tip.offsetWidth-8,ev.clientX+16))+'px';tip.style.top=Math.max(8,Math.min(innerHeight-tip.offsetHeight-8,ev.clientY+16))+'px'}
const hide=()=>tip.style.display='none';

// ------ Sequence chart ------
const nbin=s=>Math.ceil(s.l/D.bin);
// Means of k bins, weighted by the bases with a value; groups end at skips
function points(s,i0,i1,k){
  const out=[],cut=[];
  for(const [a,b,t] of s.r)if(t===2){const x=Math.floor(a/D.bin),y=Math.ceil(b/D.bin);cut.push(x,x+1,y-1,y)}
  cut.sort((x,y)=>x-y);
  for(let i=i0,c=0;i<i1;){
    while(c<cut.length&&cut[c]<=i)++c;
    const j=Math.min(i+k,i1,c<cut.length?cut[c]:i1),v=s.v.map((x,c)=>{let w=0,t=0;for(let q=i;q<j;++q)if(x[q]!=null){const l=s.w[c][q]!=null?s.w[c][q]:Math.min(D.bin,s.l-q*D.bin);w+=l;t+=l*x[q]}return w?t/w/1e4:null});
    let a=i*D.bin,b=Math.min(j*D.bin,s.l);
    for(const [x,y,t] of s.r)if(t===2&&x<b&&a<y){if(x<=a&&b<=y){v.fill(null);break}if(x<=a)a=y;else if(b<=y)b=x}
    out.push({a,b,v});
    i=j;
  }
  return out;
}
const skipped=(s,p,q)=>s.r.some(([a,b,t])=>t===2&&a<(q.a+q.b)/2&&(p.a+p.b)/2<b);
function trace(g,s,p,c,X,Y,y0,area){
  let l='',a='',run=[];
  const end=()=>{if(run.length>1){l+='M'+run.join('L');a+=`M${run[0][0]},${y0}L${run.join('L')}L${run[run.length-1][0]},${y0}Z`}else if(run.length)el('circle',{cx:run[0][0],cy:run[0][1],r:2,class:'pt '+cls(c)},g);run=[]};
  p.forEach((q,i)=>{if(i&&skipped(s,p[i-1],q))end();q.v[c]==null?end():run.push([X((q.a+q.b)/2).toFixed(1),Y(q.v[c]).toFixed(1)])});
  end();
  if(area)el('path',{d:a,class:'ar '+cls(c)},g);
  el('path',{d:l,class:'ln '+cls(c)},g);
}
const panel=c=>c===0?0:G&&c===FST?2:1,ymax=[0,0,0];
for(const s of SH)s.v.forEach((x,c)=>{for(const v of x)if(v!=null&&v>ymax[panel(c)])ymax[panel(c)]=v});
const PN=[['Syntenic diversity',G?170:220,4],['Syntenic diversity by group',120,3],['Syntenic Fst',80,2]].slice(0,G?3:1).map(([t,h,n],i)=>{const [m,st]=scale(ymax[i]/1e4,n);return {t,h,m,st}});
PN.reduce((y,q)=>(q.y0=y,q.y1=y+q.h,q.y1+38),20);
let cur=0,va=0,vb=SH[0].l,drag=null;
const unit=()=>vb>=1e6?[1e6,' Mb']:vb>=1e3?[1e3,' kb']:[1,' bp'];
function span(a,b,w){const [u,n]=unit(),d=Math.max(0,Math.ceil(-Math.log10(w/u)-1e-9));return (a/u).toFixed(d)+' – '+(b/u).toFixed(d)+n}
function drawSeq(){
  const s=SH[cur],svg=$('sv'),L=44,T=PN[0].y0,yb=PN[PN.length-1].y1,W=frame(svg,yb+24),pw=W-L-16;
  const i0=Math.floor(va/D.bin),i1=Math.min(nbin(s),Math.ceil(vb/D.bin)),k=Math.max(1,Math.ceil((i1-i0)/(pw/3))),p=points(s,i0,i1,k);
  const X=bp=>L+(bp-va)/(vb-va)*pw,Y=(c,v)=>{const q=PN[panel(c)];return q.y1-v/q.m*q.h};
  el('rect',{x:L,y:0,width:pw,height:yb+1},el('clipPath',{id:'clip'},svg));
  for(const q of PN){text(svg,L,q.y0-9,q.t,{class:'ttl'});grid(svg,L,W-16,q.y1,q.y0,q.m,q.st,num)}
  const g=el('g',{'clip-path':'url(#clip)'},svg),R=[],F=PN[2];
  for(const [a,b,k] of s.r)if(b>va&&a<vb)el('rect',{x:X(Math.max(a,va)),y:T,width:X(Math.min(b,vb))-X(Math.max(a,va)),height:yb-T,class:'rg'+k},g);
  if(G)for(const q of p)if(q.v[FST]==null)R.length&&R[R.length-1][1]===q.a?R[R.length-1][1]=q.b:R.push([q.a,q.b]);
  for(const [a,b] of R)el('rect',{x:X(a),y:F.y0,width:X(b)-X(a),height:F.h,class:'nd'},g);
  if(R.length){const x=L+7*F.t.length+8;el('rect',{x,y:F.y0-18,width:10,height:10,rx:2,class:'nd key'},svg);text(svg,x+15,F.y0-9,'undefined')}
  for(let c=s.v.length-1;c>=0;--c)if(!hidden.has(c))trace(g,s,p,c,X,v=>Y(c,v),PN[panel(c)].y1,panel(c)!==1);
  const r=(vb-va)/Math.max(2,pw/110),e=10**Math.floor(Math.log10(r)),st=[1,2,5,10].map(x=>x*e).find(x=>x>=r),[u,un]=unit(),dg=Math.max(0,Math.ceil(-Math.log10(st/u)-1e-9));
  for(let t=Math.ceil(va/st);t*st<=vb;++t){const x=X(t*st),lb=(t*st/u).toFixed(dg)+un;el('line',{x1:x,x2:x,y1:yb,y2:yb+4,class:'axis'},svg);text(svg,x,yb+16,lb,{'text-anchor':x+3.5*lb.length>W?'end':'middle'})}
  const cross=el('line',{class:'cross',y1:T,y2:yb,visibility:'hidden'},svg),dots=s.v.map((_,c)=>el('circle',{r:4,class:'dot '+cls(c),visibility:'hidden'},svg));
  const box=el('rect',{class:'brush',y:T,height:yb-T,visibility:'hidden'},svg),hit=el('rect',{x:L,y:T,width:pw,height:yb-T,fill:'transparent',style:'cursor:crosshair'},svg);
  const bpAt=x=>va+Math.max(0,Math.min(1,(x-svg.getBoundingClientRect().left-L)/pw))*(vb-va);
  const name=c=>c===0?(G?'all genomes':'syntenic diversity'):c===FST?'syntenic Fst':esc(D.groups[c-1][0]);
  hit.onpointerdown=ev=>{drag=ev.clientX;hit.setPointerCapture(ev.pointerId)};
  hit.onpointermove=ev=>{
    if(drag!==null){const a=X(bpAt(drag)),b=X(bpAt(ev.clientX));set(box,{x:Math.min(a,b),width:Math.abs(b-a),visibility:'visible'});hide();return}
    const b=bpAt(ev.clientX),rg=s.r.find(([a,e])=>a<=b&&b<e),sk=rg&&rg[2]===2,q0=p.find(q=>b<q.b)||p[p.length-1];
    const q=sk?{a:rg[0],b:rg[1],v:q0.v.map(()=>null)}:q0,x=sk?X(b):X((q.a+q.b)/2);
    set(cross,{x1:x,x2:x,visibility:'visible'});
    dots.forEach((d,c)=>set(d,q.v[c]==null||hidden.has(c)?{visibility:'hidden'}:{cx:x,cy:Y(c,q.v[c]),visibility:'visible'}));
    show(ev,`<span>${esc(s.name)}: ${span(q.a,q.b,D.bin)}</span>`+(rg?`<br><span>${rg[2]===1?'compared as whole sequences':'left out (--skip)'}</span>`:'')+s.v.map((_,c)=>`<br>${G?key(c):''}`+(c===FST&&q.v[c]==null?'<span>Fst undefined here</span>':`<b>${val(q.v[c])}</b> ${name(c)}`)).join(''));
  };
  hit.onpointerup=ev=>{
    if(drag===null)return;
    const a=bpAt(drag),b=bpAt(ev.clientX);
    drag=null;set(box,{visibility:'hidden'});
    if(Math.abs(X(b)-X(a))>4)zoom(Math.min(a,b),Math.max(a,b));
  };
  hit.onpointerleave=()=>{if(drag===null){hide();set(cross,{visibility:'hidden'});dots.forEach(d=>set(d,{visibility:'hidden'}))}};
  hit.ondblclick=()=>zoom(0,s.l);
  $('facts').textContent=[len(s.l),'mean '+val(s.d)].concat(G?['Fst '+val(s.f)]:[]).join(' · ');
  $('cap').textContent=[`${len(k*D.bin)} bins`].concat(va>0||vb<s.l?[span(va,vb,k*D.bin)]:[],s.r.some(r=>r[2]===1)?['gray: compared as whole sequences']:[],s.r.some(r=>r[2]===2)?['light gray: left out']:[],D.other?[`the ${int(SH.length)} longest of ${int(A.n)} sequences`]:[],['drag to zoom in, double-click to zoom out']).join(' · ');
}
function zoom(a,b){
  const s=SH[cur],m=Math.min(s.l,20*D.bin);
  if(b-a<m){a=Math.max(0,Math.min((a+b-m)/2,s.l-m));b=a+m}
  va=a;vb=b;drawSeq();
}
function pick(i,scroll){
  if(i<0||i>=SH.length)return;
  hide();cur=i;va=0;vb=SH[i].l;drawSeq();
  $('pick').value=i;$('prev').disabled=i===0;$('next').disabled=i===SH.length-1;
  $('tab').querySelectorAll('tr[data-i]').forEach(r=>r.classList.toggle('on',+r.dataset.i===i));
  if(scroll)$('seq').scrollIntoView({behavior:'smooth',block:'nearest'});
}

// ------ Bar charts ------
function bars(svg,x0,x1,B,xt,f){
  const [max,step]=scale(Math.max(...B.map(b=>b.v)),5),L=14+6.5*Math.max(f(max).length,f(step).length),T=10,H=170,y0=T+H,W=frame(svg,y0+24),pw=W-L-18,X=x=>L+(x-x0)/(x1-x0)*pw,Y=v=>y0-v/max*H;
  grid(svg,L,W-18,y0,T,max,step,f);
  let last=-1e9;
  for(const [x,s] of xt)if(X(x)-last>s.length*6.5+6)text(svg,last=X(x),y0+16,s,{'text-anchor':'middle'});
  for(const b of B){
    const a=X(b.a),w=X(b.b)-a,bw=Math.max(1,Math.min(24,w-2)),x=a+(w-bw)/2,y=Y(b.v),r=Math.min(4,bw/2,y0-y);
    const bar=el('path',{d:`M${x},${y0}V${y+r}Q${x},${y} ${x+r},${y}H${x+bw-r}Q${x+bw},${y} ${x+bw},${y+r}V${y0}Z`,class:'bar'},svg);
    const hit=el('rect',{x:a,y:T,width:w,height:H,fill:'transparent'},svg);
    hit.onpointermove=ev=>{bar.classList.add('hi');show(ev,b.t)};
    hit.onpointerleave=()=>{bar.classList.remove('hi');hide()};
  }
}
function drawHist(){
  const B=D.hist.map((bp,b)=>({a:b/20,b:(b+1)/20,v:bp/(A.dl||1),t:`<b>${pct(bp/(A.dl||1))}</b> · ${len(bp)}<br><span>diversity ${(b/20).toFixed(2)} – ${((b+1)/20).toFixed(2)}</span>`}));
  bars($('hist'),0,1,B,[0,.2,.4,.6,.8,1].map(x=>[x,String(x)]),x=>+(100*x).toFixed(2)+'%');
  $('hcap').textContent=[A.dl?`Above 0; the other ${pct(A.z)} is at 0`:'',NA?`${pct(NA)} of the reference is NA`:''].filter(x=>x).join('; ')+'.';
}
function drawIns(){
  const n=D.car[0].length-1,m=Math.ceil(n/50),B=[],st=Math.max(1,Math.floor(scale(n,8)[1])),xt=[[1,'1']],count=v=>Number.isInteger(v)?int(v):'';
  for(let c=1;c<=n;c+=m){
    const e=Math.min(c+m-1,n);let v=0,bp=0;
    for(let q=c;q<=e;++q)v+=D.car[0][q],bp+=D.car[1][q];
    B.push({a:c-.5,b:e+.5,v,t:`<b>${int(v)}</b> insertion${v===1?'':'s'} · ${len(bp)}<br><span>carried by ${c<e?c+'–'+e:c} genome${e>1?'s':''}</span>`});
  }
  for(let t=st;t<=n;t+=st)if(t>1)xt.push([t,String(t)]);
  bars($('car'),.5,n+.5,B,xt,count);
  const [lc,lb]=D.lenh,edge=i=>[1,2,5][i%3]*10**Math.floor(i/3),i0=lc.findIndex(v=>v>0),i1=lc.length-1,LB=[],LT=[];
  for(let i=i0;i<=i1;++i)LB.push({a:i,b:i+1,v:lc[i],t:`<b>${int(lc[i])}</b> insertion${lc[i]===1?'':'s'} · ${len(lb[i])}<br><span>${len(edge(i))} – ${len(edge(i+1))}</span>`});
  for(let i=i0;i<=i1+1;++i){const x=edge(i);if(i1-i0<12||i%3===0)LT.push([i,x>=1e6?x/1e6+'M':x>=1e3?x/1e3+'k':String(x)])}
  bars($('lenh'),i0,i1+1,LB,LT,count);
}

// ------ Page ------
document.title=`SynDiv · ${D.prefix}`;
$('ttl').textContent='SynDiv '+D.version;
$('pfx').textContent=D.prefix;
const kpi=[['Genomes',int(D.genomes),`${int(D.genomes-1)} sample${D.genomes===2?'':'s'} + reference`],['Reference',len(A.l),`${int(A.n)} sequence${A.n>1?'s':''}`],
  ['Mean syntenic diversity',val(A.d),''],['All genomes syntenic',pct(A.z),NA?'of the bases with 2+ genomes':'of the reference']];
if(G)kpi.push(['Syntenic Fst',val(A.f),`${G} group${G>1?'s':''}`]);
if(D.ins)kpi.push(['Insertions',int(A.i),len(A.ib)+' in all genomes, each base once'+(A.i?` · diversity ${val(D.insd)}`:'')]);
$('kpis').innerHTML=kpi.map(([a,b,c])=>`<div class="kpi"><span>${a}</span><b>${b}</b><small>${c}</small></div>`).join('');
$('leg').innerHTML=D.groups.map((g,i)=>`<span data-c="${i+1}">${key(i+1)}${esc(g[0])} (${int(g[1])})</span>`).join('')+(G>GP?`<small>${GP} largest of ${G} groups</small>`:'');
$('leg').onclick=ev=>{const e=ev.target.closest('[data-c]');if(!e)return;const c=+e.dataset.c;hidden.has(c)?hidden.delete(c):hidden.add(c);e.classList.toggle('off',hidden.has(c));drawSeq()};
const dmax=Math.max(...SH.map(s=>s.d??0),D.other?.d??0)||1,meter=d=>d==null?'NA':`<span class="meter"><i style="width:${(100*d/dmax).toFixed(1)}%"></i></span>${val(d)}`;
const cells=s=>[esc(s.name),len(s.l),s.g?int(s.g):'',meter(s.d),pct(s.z)].concat(G?[val(s.f)]:[],D.ins?[int(s.i)]:[]);
$('tab').innerHTML=`<thead><tr><th>${['Sequence','Length','Genomes','Mean diversity','All syntenic'].concat(G?['Fst']:[],D.ins?['Insertions']:[]).join('</th><th>')}</th></tr></thead><tbody>`
  +SH.map((s,i)=>`<tr data-i="${i}"><td>${cells(s).join('</td><td>')}</td></tr>`).join('')
  +(D.other?`<tr class="other"><td>${cells(Object.assign({},D.other,{name:int(D.other.n)+' shorter sequence'+(D.other.n>1?'s':'')})).join('</td><td>')}</td></tr>`:'')+'</tbody>';
$('foot').innerHTML=`${esc(D.date)} · 02-result/: ${D.files.map(esc).join(', ')}<details><summary>Command</summary><code>${esc(D.command)}</code></details>`;
$('pick').innerHTML=SH.map((s,i)=>`<option value="${i}">${esc(s.name)}</option>`).join('');
$('pick').onchange=ev=>pick(+ev.target.value);
$('prev').onclick=()=>pick(cur-1);
$('next').onclick=()=>pick(cur+1);
$('tab').onclick=ev=>{const r=ev.target.closest('tr[data-i]');if(r)pick(+r.dataset.i,true)};
addEventListener('keydown',ev=>{if(ev.target.tagName!=='SELECT'&&(ev.key==='ArrowLeft'||ev.key==='ArrowRight'))pick(cur+(ev.key==='ArrowLeft'?-1:1))});
const insCharts=D.ins&&A.i>0;
document.querySelectorAll('.ins').forEach(e=>e.hidden=!insCharts);
const drawBars=()=>{drawHist();if(insCharts)drawIns()};
let frameId=0;
addEventListener('resize',()=>{cancelAnimationFrame(frameId);frameId=requestAnimationFrame(()=>{drawSeq();drawBars()})});
pick(0);drawBars();
</script></body></html>
)HTML";

// '<' escaped, so no name can close the script.
static std::string json_string(const std::string& s) {
    std::string o = "\"";
    for (unsigned char c : s) {
        if (c == '"' || c == '\\') {
            o += '\\', o += static_cast<char>(c);
        } else if (c < 0x20 || c == '<') {
            char u[8];
            std::snprintf(u, sizeof(u), "\\u%04x", c);
            o += u;
        } else {
            o += static_cast<char>(c);
        }
    }
    return o + '"';
}

namespace {

struct Stat {
    int64_t n, len, def, zero, fst_len, ins, ins_bp;
    double div, fst;
};

struct Plot {
    int tid;
    int64_t genomes, n_grp;
    bool base;
    Stat st;
    std::string bins, regions;
};

struct Page {
    int64_t bin, ins_len;
    double ins_div;
    std::vector<int> grp;
    std::vector<int64_t> grp_size, hist, car_n, car_bp, len_n, len_bp;
    std::vector<Plot> seq;
    Stat other;
};

}  // namespace

static void read_ins(const std::string& path, const Ref& ref, int64_t n, Page& pg) {
    const int n_seq = static_cast<int>(ref.seq.size());
    pg.car_n.assign(n + 1, 0), pg.car_bp.assign(n + 1, 0);
    BGZF* fp = bgzf_open(path.c_str(), "r");
    kstring_t s = KS_INITIALIZE;
    int ret = -2;
    size_t j = 0;
    for (int t = 0; fp && (ret = bgzf_getline(fp, '\n', &s)) >= 0;) {
        if (s.l == 0 || s.s[0] == '#') continue;
        char* p = std::strchr(s.s, '\t');
        const std::string chrom(s.s, p ? p - s.s : 0);
        int64_t f[6] = {0};
        for (int i = 0; p && i < 6; ++i) f[i] = std::strtoll(p, &p, 10);
        while (t < n_seq && ref.seq[t].name != chrom) ++t;
        if (t == n_seq || f[3] < 1 || f[3] > n) {
            error_stream() << path << ": unexpected row: " << s.s << '\n';
            std::exit(1);
        }
        while (j < pg.seq.size() && pg.seq[j].tid < t) ++j;
        Stat& x = j < pg.seq.size() && pg.seq[j].tid == t ? pg.seq[j].st : pg.other;
        ++x.ins, x.ins_bp += f[2];
        ++pg.car_n[f[3]], pg.car_bp[f[3]] += f[2];
        if (f[4] > 0) pg.ins_len += f[2], pg.ins_div += static_cast<double>(f[2]) * (static_cast<double>(f[4] - f[5]) / static_cast<double>(f[4]));
        int c = 0;
        int64_t m = 1;
        for (; m * 10 <= f[2]; m *= 10) c += 3;
        c += f[2] >= 5 * m ? 2 : f[2] >= 2 * m;
        if (c >= static_cast<int>(pg.len_n.size())) pg.len_n.resize(c + 1), pg.len_bp.resize(c + 1);
        ++pg.len_n[c], pg.len_bp[c] += f[2];
    }
    if (ret < -1) {
        error_stream() << "cannot read " << path << '\n';
        std::exit(1);
    }
    ks_free(&s);
    bgzf_close(fp);
}

// Statistics and plot bins from cal.bed.gz (and fst.bed.gz); w: bases with an Fst value where fewer than the bin.
static void read_segs(const CalOpt& opt, const Ref& ref, int G, Page& pg) {
    const std::string cal = result_path(opt, ".cal.bed.gz"), fst = result_path(opt, ".fst.bed.gz");
    const int n_seq = static_cast<int>(ref.seq.size()), ns = 1 + static_cast<int>(pg.grp.size()) + (G > 0);
    const size_t nc = G ? G + 2 : 1;
    Handle<SegReader> r = seg_read_open(cal);
    BGZF* fp = G ? bgzf_open(fst.c_str(), "r") : nullptr;
    if (G && !fp) {
        error_stream() << "cannot open " << fst << '\n';
        std::exit(1);
    }
    kstring_t s = KS_INITIALIZE;
    std::vector<double> v(ns), sum(ns);
    std::vector<int64_t> def(ns);
    std::vector<std::string> col(ns), wcol(ns);
    Plot* p = nullptr;
    size_t j = 0;
    int64_t n_bin = 0;
    pg.hist.assign(20, 0);
    Seg g;
    for (int t = -1; seg_read(*r, g);) {
        if (g.pairs.size() != nc) {
            error_stream() << cal << " does not have the columns of the " << G << " groups\n";
            std::exit(1);
        }
        if (g.p0 == 0) {
            while (++t < n_seq && ref.seq[t].name != g.chrom) {}
            while (j < pg.seq.size() && pg.seq[j].tid < t) ++j;
            p = j < pg.seq.size() && pg.seq[j].tid == t ? &pg.seq[j] : nullptr;
            n_bin = 0;
        }
        if (p && !p->base && g.region == RG_BASE) {
            p->base = true, p->genomes = c2_inv(g.pairs[0]);
            for (int k = 0; k < G; ++k) p->n_grp += g.pairs[k + 2] > 0;
        } else if (p && !p->base && g.region == RG_WHOLE) {
            p->genomes = std::max(p->genomes, c2_inv(g.pairs[0]));
        }
        if (p && g.region != RG_BASE)
            p->regions += (p->regions.empty() ? "[" : ",[") + std::to_string(g.p0) + ',' + std::to_string(g.p1) + ',' + std::to_string(g.region) + ']';
        // ------ Series ------
        const int64_t l = g.p1 - g.p0, P = g.pairs[0], d = P - g.syn[0];
        for (int c = 0; c < ns - (G > 0); ++c) {
            const size_t k = c ? pg.grp[c - 1] + 2 : 0;
            v[c] = g.pairs[k] ? static_cast<double>(g.pairs[k] - g.syn[k]) / static_cast<double>(g.pairs[k]) : NAN;
        }
        if (G) {
            int ret = -2;
            while ((ret = bgzf_getline(fp, '\n', &s)) >= 0 && s.l > 0 && s.s[0] == '#') {}
            char* q = ret >= 0 ? std::strchr(s.s, '\t') : nullptr;
            if (!q || std::strtoll(q + 1, &q, 10) != g.p0 || std::strtoll(q, &q, 10) != g.p1) {
                error_stream() << "cannot read the row of " << g.chrom << ':' << g.p0 << '-' << g.p1 << " in " << fst << '\n';
                std::exit(1);
            }
            q = std::strrchr(s.s, '\t') + 1;
            v[ns - 1] = std::strcmp(q, "NA") == 0 ? NAN : std::strtod(q, nullptr);
        }
        // ------ Statistics ------
        Stat& x = p ? p->st : pg.other;
        if (P > 0) {
            x.def += l, x.div += static_cast<double>(l) * v[0];
            if (d == 0) x.zero += l;
            else pg.hist[(20 * d + P - 1) / P - 1] += l;
        }
        if (G && !std::isnan(v[ns - 1])) x.fst_len += l, x.fst += static_cast<double>(l) * v[ns - 1];
        // ------ Bins ------
        for (int64_t a = g.p0; p && a < g.p1;) {
            const int64_t e = std::min(g.p1, (a / pg.bin + 1) * pg.bin);
            for (int c = 0; c < ns; ++c)
                if (!std::isnan(v[c])) sum[c] += static_cast<double>(e - a) * v[c], def[c] += e - a;
            if ((a = e) % pg.bin != 0 && a < g.len) continue;
            for (int c = 0; c < ns; ++c) {
                if (n_bin) col[c] += ',', wcol[c] += ',';
                if (def[c]) col[c] += std::to_string(std::lround(sum[c] / static_cast<double>(def[c]) * 1e4));
                if (def[c] && def[c] < a - n_bin * pg.bin) wcol[c] += std::to_string(def[c]);
            }
            std::fill(sum.begin(), sum.end(), 0.0), std::fill(def.begin(), def.end(), 0), ++n_bin;
        }
        if (p && g.p1 == g.len) {
            for (int c = 0; c < ns; ++c) p->bins += (c ? ",[" : "v:[[") + col[c] + ']';
            for (int c = 0; c < ns; ++c) p->bins += (c ? ",[" : "],w:[[") + wcol[c] + ']';
            p->bins += ']';
            p->bins += ",r:[" + p->regions + ']';
            for (std::string& c : col) c.clear();
            for (std::string& c : wcol) c.clear();
        }
    }
    ks_free(&s);
    if (fp) bgzf_close(fp);
}

static void write_page(const CalOpt& opt, const Ref& ref, const Groups& grp, int64_t n, const Page& pg) {
    const std::string path = result_path(opt, ".html");
    const auto num = [](double x) { return std::isnan(x) ? std::string("null") : format_float(x); };
    const auto mean = [](double sum, int64_t len) { return len ? sum / static_cast<double>(len) : NAN; };
    const auto list = [](const std::vector<int64_t>& v) {
        std::string s = "[";
        for (size_t i = 0; i < v.size(); ++i) s += (i ? "," : "") + std::to_string(v[i]);
        return s + ']';
    };
    const auto row = [&](const Stat& x) {
        return "n:" + std::to_string(x.n) + ",l:" + std::to_string(x.len) + ",dl:" + std::to_string(x.def) + ",d:" + num(mean(x.div, x.def)) + ",z:" + num(mean(static_cast<double>(x.zero), x.def))
               + ",f:" + num(mean(x.fst, x.fst_len)) + ",i:" + std::to_string(x.ins) + ",ib:" + std::to_string(x.ins_bp);
    };
    Stat all = pg.other;
    std::string seqs;
    for (const Plot& p : pg.seq) {
        const Stat& x = p.st;
        all.n += x.n, all.len += x.len, all.def += x.def, all.zero += x.zero, all.fst_len += x.fst_len, all.ins += x.ins, all.ins_bp += x.ins_bp, all.div += x.div, all.fst += x.fst;
        seqs += std::string(seqs.empty() ? "" : ",\n") + "{name:" + json_string(ref.seq[p.tid].name) + ",g:" + std::to_string(p.genomes) + ",gv:" + std::to_string(p.n_grp) + ',' + row(x) + ',' + p.bins + '}';
    }
    std::string files = json_string(opt.win.prefix + ".cal.bed.gz"), groups;
    if (!grp.name.empty()) files += ',' + json_string(opt.win.prefix + ".fst.bed.gz");
    if (opt.ins) files += ',' + json_string(opt.win.prefix + ".ins.bed.gz");
    files += ',' + json_string(opt.win.prefix + ".win.bed.gz");
    for (int k : pg.grp) groups += std::string(groups.empty() ? "[" : ",[") + json_string(grp.name[k]) + ',' + std::to_string(pg.grp_size[k]) + ']';
    std::string page = PAGE_HEAD;
    page += "const D={prefix:" + json_string(opt.win.prefix) + ",version:" + json_string(program::version) + ",date:" + json_string(getTime()) + ",command:" + json_string(opt.win.command)
            + ",files:[" + files + "],genomes:" + std::to_string(n + 1) + ",ng:" + std::to_string(grp.name.size()) + ",groups:[" + groups + "],ins:" + (opt.ins ? "1" : "0")
            + ",insd:" + num(mean(pg.ins_div, pg.ins_len)) + ",bin:" + std::to_string(pg.bin) + ",\ncar:[" + list(pg.car_n) + ',' + list(pg.car_bp) + "],lenh:[" + list(pg.len_n) + ','
            + list(pg.len_bp) + "],\nhist:" + list(pg.hist) + ",\nall:{" + row(all) + "},\nother:" + (pg.other.n ? '{' + row(pg.other) + '}' : std::string("null")) + ",\nseq:[" + seqs + "]};\n";
    page += PAGE_SCRIPT;
    FILE* fp = std::fopen((path + ".tmp").c_str(), "w");
    if (!fp || std::fwrite(page.data(), 1, page.size(), fp) != page.size() || std::fclose(fp) != 0) {
        error_stream() << "cannot write " << path << ".tmp\n";
        std::exit(1);
    }
    commit_files({path});
}

// Plot the longest sequences with one bin size and the largest groups.
void write_html(const CalOpt& opt, const Ref& ref, const std::vector<Sample>& smp, const Groups& grp) {
    stage_stream() << "Writing the overview to " << result_path(opt, ".html") << " ...\n";
    const int n_seq = static_cast<int>(ref.seq.size()), G = static_cast<int>(grp.name.size());
    Page pg{};
    const auto longer = [&](int a, int b) { return ref.seq[a].len > ref.seq[b].len || (ref.seq[a].len == ref.seq[b].len && a < b); };
    std::vector<int> top;
    for (int t = 0; t < n_seq; ++t) {
        ++pg.other.n, pg.other.len += ref.seq[t].len;
        if (ref.seq[t].len == 0 || (top.size() == MAX_PLOTTED && !longer(t, top[0]))) continue;
        if (top.size() == MAX_PLOTTED) std::pop_heap(top.begin(), top.end(), longer), top.pop_back();
        top.push_back(t), std::push_heap(top.begin(), top.end(), longer);
    }
    std::sort(top.begin(), top.end());
    int64_t max_len = 0;
    for (int t : top) {
        Plot p{};
        p.tid = t, p.st.n = 1, p.st.len = ref.seq[t].len;
        pg.seq.push_back(p);
        --pg.other.n, pg.other.len -= p.st.len, max_len = std::max(max_len, p.st.len);
    }
    const auto n_bins = [&](int64_t bin) {
        int64_t nb = 0;
        for (const Plot& p : pg.seq) nb += (p.st.len + bin - 1) / bin;
        return nb;
    };
    pg.bin = 1;
    for (int i = 0; pg.bin * LONGEST_BINS < max_len || n_bins(pg.bin) > MAX_BINS; ++i) pg.bin = i % 3 == 1 ? pg.bin / 2 * 5 : pg.bin * 2;
    pg.grp_size.assign(G, 0);
    for (int k : grp.of)
        if (k >= 0) ++pg.grp_size[k];
    for (int k = 0; k < G; ++k) pg.grp.push_back(k);
    std::stable_sort(pg.grp.begin(), pg.grp.end(), [&](int a, int b) { return pg.grp_size[a] > pg.grp_size[b]; });
    pg.grp.resize(std::min(G, MAX_GROUPS));
    std::sort(pg.grp.begin(), pg.grp.end());
    if (opt.ins) read_ins(result_path(opt, ".ins.bed.gz"), ref, static_cast<int64_t>(smp.size()), pg);
    read_segs(opt, ref, G, pg);
    write_page(opt, ref, grp, static_cast<int64_t>(smp.size()), pg);
}
