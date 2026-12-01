import {align,add,sub,mul,cross,dot,unit} from './math.js';
const copy=p=>p.map(c=>c.map(x=>x.slice()));
const length=x=>Math.hypot(...x);
const combine=(a,b,s)=>a.map((v,i)=>v+s*b[i]);
// Each bond has a regular spherical chart centered on its starting direction.
// Differentiating the optimally aligned squared residual uses the envelope theorem.
export class BondObjective{
 constructor(pair,direction='minimize',target='both'){
  this.base=copy(pair);this.sign=direction==='maximize'?-1:1;this.bonds=[];
  for(let c=0;c<2;c++)if(target==='both'||target===(c===0?'a':'b'))for(let j=1;j<pair[c].length;j++){
   let u=unit(sub(pair[c][j],pair[c][j-1])),e=unit(cross(u,Math.abs(u[0])<.8?[1,0,0]:[0,1,0]));
   this.bonds.push({c,j,u,e,v:cross(u,e)});
  }
  this.size=2*this.bonds.length;
 }
 evaluate(x){
  let pair=copy(this.base),derivatives=[];
  this.bonds.forEach(({c,j,u,e,v},k)=>{
   let t=x[2*k],p=x[2*k+1],w=add(mul(u,Math.cos(t)),mul(e,Math.sin(t)));
   let bond=add(mul(w,Math.cos(p)),mul(v,Math.sin(p)));
   pair[c][j]=add(pair[c][j-1],bond);
   derivatives.push([mul(add(mul(u,-Math.sin(t)),mul(e,Math.cos(t))),Math.cos(p)),add(mul(w,-Math.sin(p)),mul(v,Math.cos(p)))]);
  });
  let fit=align(...pair),N=pair[0].length,res=fit.a.map((p,i)=>sub(p,fit.fitted[i]));
  let ga=res.map(r=>mul(r,2*this.sign/N)),gb=res.map(r=>fit.R[0].map((_,j)=>-2*this.sign/N*fit.R.reduce((s,row,i)=>s+row[j]*r[i],0)));
  let tails=[ga,gb].map(g=>{let out=[],sum=[0,0,0];for(let j=N-1;j>=0;j--){sum=add(sum,g[j]);out[j]=sum;}return out;});
  let g=this.bonds.flatMap(({c,j},k)=>derivatives[k].map(d=>dot(tails[c][j],d)));
  return {f:this.sign*fit.rmsd**2,g,pair,rmsd:fit.rmsd};
 }
}
export class LocalOptimizer{
 constructor(pair,direction='minimize',target='both'){
  this.objective=new BondObjective(pair,direction,target);this.x=Array(this.objective.size).fill(0);this.state=this.objective.evaluate(this.x);
  this.memory=[];this.iterations=0;this.evaluations=1;this.done=false;this.reason='';this.update();
 }
 update(){this.pair=this.state.pair;this.score=this.state.rmsd;this.gradientNorm=length(this.state.g);}
 finish(reason){this.done=true;this.reason=reason;}
 // Strong Wolfe bracket/zoom. A failed search is reported, never called convergence.
 lineSearch(d){
  let start=this.state,slope=dot(start.g,d),c1=1e-4,c2=.9;
  const sample=a=>{this.evaluations++;let x=combine(this.x,d,a),s=this.objective.evaluate(x);return {a,x,s,der:dot(s.g,d)};};
  const sufficient=q=>Number.isFinite(q.s.f)&&q.s.f<=start.f+c1*q.a*slope;
  const zoom=(lo,hi)=>{for(let k=0;k<36;k++){let q=sample((lo.a+hi.a)/2);if(!sufficient(q)||q.s.f>=lo.s.f)hi=q;else{if(Math.abs(q.der)<=-c2*slope)return q;if(q.der*(hi.a-lo.a)>=0)hi=lo;lo=q;}if(Math.abs(hi.a-lo.a)<1e-14)break;}return null;};
  let prev={a:0,s:start},a=Math.min(1,1/Math.max(1,length(d)));
  for(let k=0;k<22;k++){let q=sample(a);if(!sufficient(q)||(k>0&&q.s.f>=prev.s.f))return zoom(prev,q);if(Math.abs(q.der)<=-c2*slope)return q;if(q.der>=0)return zoom(q,prev);prev=q;a*=2;}
  return null;
 }
 tick(){
  if(this.done)return false;
  if(this.gradientNorm<1e-7){this.finish('Stationary point reached');return false;}
  let q=this.state.g.slice(),alpha=[];
  for(let i=this.memory.length-1;i>=0;i--){let h=this.memory[i];alpha[i]=h.rho*dot(h.s,q);q=combine(q,h.y,-alpha[i]);}
  let last=this.memory.at(-1),scale=last?dot(last.s,last.y)/dot(last.y,last.y):1,r=mul(q,scale);
  for(let i=0;i<this.memory.length;i++){let h=this.memory[i],beta=h.rho*dot(h.y,r);r=combine(r,h.s,alpha[i]-beta);}
  let d=mul(r,-1);if(dot(d,this.state.g)>=-1e-12*length(d)*this.gradientNorm){this.memory=[];d=mul(this.state.g,-1);}
  let next=this.lineSearch(d);
  if(!next&&this.memory.length){this.memory=[];next=this.lineSearch(mul(this.state.g,-1));}
  if(!next){this.finish('Line search stalled (alignment may be nonsmooth)');return false;}
  let s=sub(next.x,this.x),y=sub(next.s.g,this.state.g),sy=dot(s,y);
  if(sy>1e-10*length(s)*length(y)){this.memory.push({s,y,rho:1/sy});if(this.memory.length>10)this.memory.shift();}
  this.x=next.x;this.state=next.s;this.iterations++;this.update();
  if(this.gradientNorm<1e-7)this.finish('Stationary point reached');else if(this.iterations>=500)this.finish('Iteration limit reached');
  return true;
 }
}
