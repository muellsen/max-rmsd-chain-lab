import {referencePair} from './reveal.js';
import {LocalOptimizer} from './optimizer.js';
import {RecordHistory} from './history.js';
import {add,sub,mul,dot,cross,norm,unit,center,align,rotateBetween,randomChain,moveBead,referenceChain,bestKnown,validSavedPair} from './math.js';
const $=id=>document.getElementById(id),colors=['#5ce1c4','#ff977c'];
let n=12,chains=[center(randomChain(n)),center(randomChain(n))],history=[],yaw=.45,pitch=-.28,zoom=1,fit,drag=null,views=[],bestPair=null,bestScore=-Infinity,trajectory=new RecordHistory(),referenceAllowed=true,optimizing=false,stopOptimization=false;
const clone=()=>chains.map(c=>c.map(p=>p.slice()));
function remember(){trajectory.beginMove();history.push(clone());if(history.length>60)history.shift();$('undo').disabled=false;}
function basis(){let right=[Math.cos(yaw),0,-Math.sin(yaw)],up=[Math.sin(yaw)*Math.sin(pitch),Math.cos(pitch),Math.cos(yaw)*Math.sin(pitch)],depth=cross(right,up);return {right,up,depth};}
function loadBest(){$('referencePreview').hidden=true;$('reveal').textContent='Reveal reference shapes';$('reveal').setAttribute('aria-expanded','false');referenceAllowed=true;bestPair=null;bestScore=-Infinity;trajectory=new RecordHistory();history=[];$('undo').disabled=true;}

function saveBest(){if(fit.rmsd>bestScore+1e-10){bestScore=fit.rmsd;bestPair=clone();}$('bestScore').textContent=bestScore.toFixed(3);$('restoreBest').disabled=!bestPair;}
function showBound(){document.querySelector('.bound-row').hidden=!referenceAllowed;if(!referenceAllowed)return;let record=bestKnown(n),recordValue=record.value??0;if(bestScore>recordValue+1e-8){$('bound').textContent=bestScore.toFixed(6);$('boundKind').textContent='Best known · your result';$('boundNote').textContent='Your best pair exceeds the stored research reference';}else{$('bound').textContent=record.value===null?'—':record.value.toFixed(6);$('boundKind').textContent=record.kind;$('boundNote').textContent=record.source;}$('boundNote').title=$('boundNote').textContent;}
function refresh(){fit=align(...chains);saveBest();trajectory.observe(fit.rmsd,chains,drag?.index>=0?(.95*(++drag.samples)/(drag.samples+8)):null);renderProgress();showBound();$('score').textContent=fit.rmsd.toFixed(3);let error=Math.max(...chains.flatMap(c=>c.slice(1).map((p,i)=>Math.abs(norm(sub(p,c[i]))-1))));$('status').textContent=error<1e-8?'All bonds fixed at 1.000.':'Bond constraint needs attention.';draw();}
function renderProgress(){$('referenceLegend').hidden=!referenceAllowed;let W=440,H=150,L=48,R=14,T=24,B=28,xMax=Math.max(1,trajectory.move),reference=referenceAllowed?bestKnown(n).value:null,pts=trajectory.points,yMax=Math.max(.1,reference??0,...pts.map(p=>p.score))*1.12;let x=m=>L+(W-L-R)*m/xMax,y=v=>H-B-(H-T-B)*v/yMax;
 let path=pts.map((p,i)=>`${i?'L':'M'} ${x(p.move)} ${y(p.score)}`).join(' '),last=pts.at(-1);let ref=reference===null?'':`<line x1="${L}" y1="${y(reference)}" x2="${W-R}" y2="${y(reference)}" stroke="#d5b576" stroke-dasharray="5 5"/><text x="${W-R}" y="${y(reference)-7}" text-anchor="end" class="reference-label">Reference ${reference.toFixed(3)}</text>`;
 $('progressGraph').innerHTML=`<line x1="${L}" y1="${H-B}" x2="${W-R}" y2="${H-B}" stroke="#536477"/><line x1="${L}" y1="${T}" x2="${L}" y2="${H-B}" stroke="#536477"/><text x="${L-8}" y="${y(yMax/1.12)+4}" text-anchor="end">${(yMax/1.12).toFixed(2)}</text><text x="${L-8}" y="${H-B+4}" text-anchor="end">0</text><text x="${L}" y="${H-7}">0</text><text x="${W-R}" y="${H-7}" text-anchor="end">${trajectory.move}</text><text x="${W/2}" y="${H-7}" text-anchor="middle">Move</text>${ref}<path d="${path}" fill="none" stroke="#5ce1c4" stroke-width="2.5" stroke-linejoin="round"/>${last?`<circle cx="${x(last.move)}" cy="${y(last.score)}" r="3.5" fill="#5ce1c4"/>`:''}`;
 $('moveCount').textContent=trajectory.move+' moves';}
function project(p,v){let b=basis();return [v.w/2+dot(p,b.right)*v.scale,v.h/2-dot(p,b.up)*v.scale,dot(p,b.depth)];}
function extent(){if(drag?.index>=0)return drag.extent;return Math.max(2,...chains[0].map(norm),...chains[1].map(norm),...fit.a.map(norm),...fit.fitted.map(norm));}
function draw(){for(let v of views){let rect=v.canvas.getBoundingClientRect(),dpr=Math.min(devicePixelRatio||1,2);v.w=rect.width;v.h=rect.height;if(v.canvas.width!==Math.round(rect.width*dpr)||v.canvas.height!==Math.round(rect.height*dpr)){v.canvas.width=Math.round(rect.width*dpr);v.canvas.height=Math.round(rect.height*dpr);}let ctx=v.ctx;ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,v.w,v.h);v.scale=Math.min(v.w,v.h)*.36/extent()*zoom;
 let bg=ctx.createRadialGradient(v.w*.5,v.h*.4,5,v.w*.5,v.h*.4,v.h*.7);bg.addColorStop(0,'#24364a');bg.addColorStop(1,v.index===2?'#1a2939':'#172435');ctx.fillStyle=bg;ctx.fillRect(0,0,v.w,v.h);
 // A sparse reference grid gives depth without competing with the chains.
 ctx.strokeStyle='#314255';ctx.lineWidth=.6;let ex=extent()*1.25;for(let i=-4;i<=4;i++){let x=i*ex/4;line(ctx,project([x,-ex*.85,-ex],v),project([x,-ex*.85,ex],v));line(ctx,project([-ex,-ex*.85,x],v),project([ex,-ex*.85,x],v));}
 if(v.index<2){let points=projectChain(chains[v.index],v);v.points=points;renderChain(ctx,points,colors[v.index],1,n<=16);}
 else{let b=fit.fitted,pa=projectChain(fit.a,v),pb=projectChain(b,v);if(true){ctx.strokeStyle='#9caac34f';ctx.lineWidth=1;ctx.setLineDash([3,5]);pa.forEach((p,i)=>line(ctx,p,pb[i]));ctx.setLineDash([]);}renderChain(ctx,pa,colors[0],.85,false);renderChain(ctx,pb,colors[1],.85,false);ctx.font='12px system-ui';ctx.fillStyle='#a5b6c8';ctx.textAlign='left';ctx.fillText('Translated + optimally rotated',18,v.h-17);}
 if(v.index<2){ctx.font='12px system-ui';ctx.fillStyle='#92a5ba';ctx.textAlign='left';ctx.fillText('3D · '+n+' vertices',18,v.h-17);}}
}
function projectChain(p,v){return p.map(x=>project(x,v));}
function line(c,a,b){c.beginPath();c.moveTo(a[0],a[1]);c.lineTo(b[0],b[1]);c.stroke();}
function renderChain(ctx,points,color,alpha,labels){ctx.save();ctx.globalAlpha=alpha;ctx.lineCap='round';for(let i=1;i<points.length;i++){ctx.strokeStyle='#090f1966';ctx.lineWidth=9;line(ctx,[points[i-1][0],points[i-1][1]+3],[points[i][0],points[i][1]+3]);ctx.strokeStyle=color;ctx.lineWidth=4;line(ctx,points[i-1],points[i]);}let order=points.map((p,i)=>({p,i})).sort((a,b)=>a.p[2]-b.p[2]);for(let {p,i} of order){let radius=i===0||i===n-1?6.8:5.1;ctx.beginPath();ctx.arc(p[0],p[1],radius,0,2*Math.PI);ctx.fillStyle=color;ctx.fill();ctx.strokeStyle='#152737';ctx.lineWidth=1.5;ctx.stroke();ctx.beginPath();ctx.arc(p[0]-1.2,p[1]-1.6,radius*.3,0,2*Math.PI);ctx.fillStyle='#ffffff90';ctx.fill();if(labels){ctx.font='11px system-ui';ctx.textAlign='center';ctx.fillStyle='#b8c9da';ctx.fillText(i+1,p[0],p[1]-12);}}ctx.restore();}
function pointer(v,e){let r=v.canvas.getBoundingClientRect();return [e.clientX-r.left,e.clientY-r.top];}
for(let [i,id] of ['viewA','viewB','viewFit'].entries()){let canvas=$(id),v={canvas,ctx:canvas.getContext('2d'),index:i};views.push(v);
 canvas.addEventListener('pointerdown',e=>{if(e.button!==0||optimizing)return;let p=pointer(v,e),selected=-1;if(i<2){let dist=20;v.points.forEach((q,j)=>{let d=Math.hypot(p[0]-q[0],p[1]-q[1]);if(d<dist){dist=d;selected=j;}});}let ex=extent();drag={v,start:p,yaw,pitch,index:selected,original:clone(),basis:basis(),scale:v.scale,extent:ex,samples:0};if(selected>=0)remember();canvas.setPointerCapture(e.pointerId);});
 canvas.addEventListener('pointermove',e=>{if(!drag||drag.v!==v)return;let p=pointer(v,e),dx=p[0]-drag.start[0],dy=p[1]-drag.start[1];if(drag.index<0){yaw=drag.yaw+dx*.008;pitch=Math.max(-1.35,Math.min(1.35,drag.pitch+dy*.008));draw();return;}let k=drag.index,c=drag.original[i];let delta=add(mul(drag.basis.right,dx/drag.scale),mul(drag.basis.up,-dy/drag.scale));chains[i]=moveBead(c,k,add(c[k],delta));refresh();});
 const end=()=>{let changed=drag?.index>=0;drag=null;if(changed)refresh();};canvas.addEventListener('pointerup',end);canvas.addEventListener('pointercancel',end);canvas.addEventListener('lostpointercapture',end);canvas.addEventListener('wheel',e=>{e.preventDefault();zoom=Math.max(.45,Math.min(3,zoom*Math.exp(-e.deltaY*.001)));draw();},{passive:false});
}
function randomize(){loadBest();chains=[center(randomChain(n)),center(randomChain(n))];refresh();}
$('random').onclick=randomize;
$('undo').onclick=()=>{if(history.length){chains=history.pop();$('undo').disabled=!history.length;refresh();}};
$('length').onchange=()=>{n=+$('length').value;loadBest();history=[];$('undo').disabled=true;chains=[center(randomChain(n)),center(randomChain(n))];zoom=1;refresh();};
$('resetView').onclick=()=>{yaw=.45;pitch=-.28;zoom=1;draw();};
$('restoreBest').onclick=()=>{if(!bestPair)return;remember();chains=bestPair.map(c=>c.map(p=>p.slice()));refresh();};
for(let i=0;i<2;i++)$('shape'+i).onchange=e=>{let kind=e.target.value;if(!kind||optimizing)return;referenceAllowed=false;remember();chains[i]=referenceChain(kind,n);e.target.value='';zoom=1;refresh();};
async function optimize(direction){if(optimizing)return;optimizing=true;stopOptimization=false;remember();const search=new LocalOptimizer(chains,direction,$('optimizeTarget').value);let controls=[...document.querySelectorAll('.toolbar button,.toolbar select,.shape-picker select,#minimize,#maximize,#optimizeTarget,#loadReference')];controls.forEach(e=>e.disabled=true);$('stopOptimize').hidden=false;let recorded=false;
 try{while(!search.done&&!stopOptimization){let accepted=false;for(let i=0;i<3&&!search.done;i++)accepted=search.tick()||accepted;if(accepted){if(recorded)trajectory.beginMove();recorded=true;chains=search.pair.map(c=>c.map(p=>p.slice()));refresh();} $('optimizerStatus').textContent=`${direction==='maximize'?'Maximizing':'Minimizing'} · ${search.iterations} L-BFGS iterations · RMSD ${search.score.toFixed(5)}`;await new Promise(resolve=>setTimeout(resolve,0));}
 $('optimizerStatus').textContent=`${stopOptimization?'Stopped':search.reason} · RMSD ${search.score.toFixed(5)} · no global-optimum guarantee`;
 }finally{refresh();optimizing=false;controls.forEach(e=>e.disabled=false);$('undo').disabled=!history.length;$('stopOptimize').hidden=true;}}
$('minimize').onclick=()=>optimize('minimize');$('maximize').onclick=()=>optimize('maximize');$('stopOptimize').onclick=()=>{stopOptimization=true;};
loadBest();
new ResizeObserver(()=>{if(fit)draw();}).observe(document.querySelector('.workspace'));refresh();

$('reveal').onclick=()=>{
 let panel=$('referencePreview'),show=panel.hidden;panel.hidden=!show;$('reveal').textContent=show?'Hide reference shapes':'Reveal reference shapes';$('reveal').setAttribute('aria-expanded',String(show));
 if(!show)return;
 let pair=referencePair(n),score=align(...pair).rmsd,max=Math.max(1,...pair.flat().flat().map(Math.abs)),scale=100/max;
 const shape=(c,offset,color)=>`<polyline points="${c.map(p=>`${offset+p[0]*scale},${125-p[1]*scale}`).join(' ')}" fill="none" stroke="${color}" stroke-width="3"/>`;
 panel.innerHTML=`<p>Reference pair · ${n} beads · measured RMSD ${score.toFixed(9)} · stored target ${bestKnown(n).value.toFixed(9)}</p><svg viewBox="0 0 640 250" role="img" aria-label="Reference rod and folded partner">${shape(pair[0],160,colors[0])}${shape(pair[1],480,colors[1])}</svg><p>Unit bonds; numerical coordinates of the V44 reference. This preview does not change your trial.</p><button id="loadReference">Load into A and B</button>`;
 $('loadReference').disabled=optimizing;
 $('loadReference').onclick=()=>{if(optimizing)return;remember();chains=referencePair(n);referenceAllowed=false;zoom=1;refresh();};
};
