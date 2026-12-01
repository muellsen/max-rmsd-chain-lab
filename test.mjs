import {referencePair} from './reveal.js';
import {LocalOptimizer,BondObjective} from './optimizer.js';
import {RecordHistory} from './history.js';
import assert from 'node:assert/strict';
import {align,randomChain,rod,fold,rotateBetween,add,sub,norm,matvec,moveBead,referenceChain,bestKnown,validSavedPair} from './math.js';
const close=(a,b,tol=1e-9)=>assert.ok(Math.abs(a-b)<tol,`${a} vs ${b}`);
const det=R=>R[0][0]*(R[1][1]*R[2][2]-R[1][2]*R[2][1])-R[0][1]*(R[1][0]*R[2][2]-R[1][2]*R[2][0])+R[0][2]*(R[1][0]*R[2][1]-R[1][1]*R[2][0]);
let seed=17;const rng=()=>{seed=(1664525*seed+1013904223)>>>0;return seed/2**32;};
for(let n of [5,8,12,24,32])for(let trial=0;trial<20;trial++){
 let A=randomChain(n,rng),B=randomChain(n,rng),theta=.82,R=[[Math.cos(theta),-Math.sin(theta),0],[Math.sin(theta),Math.cos(theta),0],[0,0,1]],T=A.map(p=>add(matvec(R,p),[7,-3,2]));
 close(align(A,T).rmsd,0);let f=align(A,B);close(f.rmsd,align(B,A).rmsd);close(det(f.R),1);assert.ok(f.rmsd<=f.raw+1e-9);
 let k=2,from=sub(A[k],A[k-1]),to=[.2,.7,-.3],edit=A.map((p,j)=>j<k?p:add(A[k-1],rotateBetween(sub(p,A[k-1]),from,to)));for(let i=1;i<n;i++)close(norm(sub(edit[i],edit[i-1])),1);
}
close(align(rod(5),fold(5)).rmsd,1.6);
for(let n of [5,8,12,32])close(align(rod(n),rod(n)).rmsd,0);
let tetra=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],mirror=tetra.map(([x,y,z])=>[-x,y,z]);assert.ok(align(tetra,mirror).rmsd>.1,'Improper reflection must not be fitted exactly');
console.log('PASS: rigid-motion invariance, proper rotations, reflection exclusion, symmetry, N=5 reference, and fixed-bond edits (100 random trials).');

for(let n of [5,12,32]){let c=randomChain(n,rng);for(let k=0;k<n;k++){let target=add(c[k],[.7,-.9,.4]),edited=moveBead(c,k,target);close(norm(sub(edited[k],target)),0);for(let j=1;j<n;j++)close(norm(sub(edited[j],edited[j-1])),1);}}
console.log('PASS: every bead, including both endpoints, follows its target and preserves every unit bond.');

for(let n of [5,8,12,16,24,32]){for(let kind of ['helix','strand','arc']){let c=referenceChain(kind,n);assert.equal(c.length,n);for(let i=1;i<n;i++)close(norm(sub(c[i],c[i-1])),1);assert.ok(validSavedPair([c,c],n));assert.ok(align(c,c).rmsd<1e-9);}assert.ok(bestKnown(n).value>0);}
close(bestKnown(5).value,1.6);assert.equal(bestKnown(24).kind,'Best known · numerical');close(bestKnown(8).value,Math.sqrt(6.5226240701763826));assert.ok(!validSavedPair([[[NaN,0,0]]],12));
console.log('PASS: all reference shapes preserve unit bonds; saved-pair validation and V44 best-known reference selection checked.');

for(let n of [24,32]){let r=bestKnown(n);close(align(rod(n),r.partner).rmsd,r.value);for(let i=1;i<n;i++)close(norm(sub(r.partner[i],r.partner[i-1])),1);}
console.log('PASS: numerical best-known references are realized by fixed-bond chain pairs.');

{let h=new RecordHistory(),p=[rod(5),fold(5)];h.observe(1,p);h.beginMove();h.observe(1.2,p);h.observe(1.4,p);assert.equal(h.move,1);assert.equal(h.records.length,2);assert.equal(h.points.length,3);assert.equal(h.records.at(-1).score,1.4);h.beginMove();h.observe(.8,p);assert.equal(h.best,1.4);assert.equal(h.points.at(-1).score,.8);let restored=new RecordHistory(JSON.parse(JSON.stringify(h.serialize())));assert.equal(restored.move,2);p[0][0][0]=999;assert.notEqual(h.records[0].pair[0][0][0],999);}
console.log('PASS: live samples preserve RMSD decreases while the personal best remains monotone.');

{let h=new RecordHistory(),p=[rod(5),fold(5)];h.observe(1,p);h.beginMove();h.observe(1.3,p,.2);h.observe(.7,p,.6);h.observe(.8,p);assert.deepEqual(h.points.map(p=>p.score),[1,1.3,.7,.8]);assert.deepEqual(h.points.map(p=>p.move),[0,.2,.6,1]);assert.equal(h.best,1.3);}
console.log('PASS: in-drag samples and final move endpoint retain the actual RMSD trajectory.');

for(let n=2;n<=16;n++){assert.ok(Number.isFinite(bestKnown(n).value));for(let kind of ['helix','strand','arc']){let c=referenceChain(kind,n);assert.equal(c.length,n);for(let i=1;i<n;i++)close(norm(sub(c[i],c[i-1])),1);}}
console.log('PASS: every length from 2 through 16 has reference shapes, fixed bonds, and a best-known value.');

for(let direction of ['minimize','maximize']){let pair=[randomChain(5,rng),randomChain(5,rng)],o=new LocalOptimizer(pair,direction),start=o.score;for(let k=0;k<2000&&!o.done;k++){let before=o.score;o.tick();assert.ok(direction==='minimize'?o.score<=before+1e-10:o.score>=before-1e-10);}assert.ok(Math.abs(o.score-start)>1e-5);for(let c of o.pair)for(let i=1;i<c.length;i++)close(norm(sub(c[i],c[i-1])),1);}
console.log('PASS: local minimizer/maximizer move RMSD monotonically in the requested direction and preserve unit bonds.');

let maxGradientError=0, results=[];
for(let n of [3,5,8,16])for(let target of ['both','a','b'])for(let direction of ['minimize','maximize']){
 let pair=[randomChain(n,rng),randomChain(n,rng)],objective=new BondObjective(pair,direction,target),x=Array.from({length:objective.size},()=>.2*(rng()-.5)),v=objective.evaluate(x);
 for(let j=0;j<x.length;j++){let h=1e-5,plus=x.slice(),minus=x.slice();plus[j]+=h;minus[j]-=h;let numeric=(objective.evaluate(plus).f-objective.evaluate(minus).f)/(2*h),error=Math.abs(numeric-v.g[j])/Math.max(1,Math.abs(numeric));maxGradientError=Math.max(error,maxGradientError);assert.ok(error<2e-6,`gradient ${error}`);}
 let o=new LocalOptimizer(pair,direction,target),start=o.score;
 while(!o.done){let before=o.score;o.tick();assert.ok(direction==='minimize'?o.score<=before+1e-10:o.score>=before-1e-10);}
 for(let c of o.pair)for(let i=1;i<n;i++)close(norm(sub(c[i],c[i-1])),1,1e-12);
 if(target==='a')assert.deepEqual(o.pair[1],pair[1]);if(target==='b')assert.deepEqual(o.pair[0],pair[0]);
 if(direction==='minimize')assert.ok(o.score<1e-5,`minimization N=${n} ${target}: ${o.score}`);
 results.push({n,target,direction,start,final:o.score,iterations:o.iterations,evaluations:o.evaluations,gradientNorm:o.gradientNorm,reason:o.reason});
}
console.log('PASS: analytic gradients checked by central differences; maximum relative/scaled error',maxGradientError);
console.log('PASS: 24 deterministic optimization runs; all minimizations reach RMSD < 1e-5; selected fixed chains unchanged exactly.');
if(process.argv.includes('--report')){let fs=await import('node:fs');fs.writeFileSync(new URL('./optimizer-validation.json',import.meta.url),JSON.stringify({seed:17,maxGradientError,results},null,2)+'\n');}

for(let n=2;n<=16;n++){let pair=referencePair(n);assert.ok(validSavedPair(pair,n));close(align(...pair).rmsd,bestKnown(n).value,1e-9);}
console.log('PASS: revealed reference pairs attain every displayed target for N=2–16 within 1e-9.');
