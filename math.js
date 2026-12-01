import {knownValues} from './known-values.js';
/* Proper-rotation Procrustes alignment, with a symmetric Jacobi eigensolver. */
export const add=(a,b)=>a.map((v,i)=>v+b[i]);
export const sub=(a,b)=>a.map((v,i)=>v-b[i]);
export const mul=(a,s)=>a.map(v=>v*s);
export const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
export const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
export const norm=a=>Math.hypot(...a);
export const unit=a=>norm(a)>1e-12?mul(a,1/norm(a)):[1,0,0];
export const center=p=>{let c=p.reduce(add,[0,0,0]).map(x=>x/p.length);return p.map(x=>sub(x,c));};
export const matvec=(R,p)=>R.map(r=>dot(r,p));
export function jacobi(S){let a=S.map(r=>r.slice()),n=a.length,V=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let k=0;k<120;k++){let p=0,q=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(a[i][j])>Math.abs(a[p][q])){p=i;q=j;}if(Math.abs(a[p][q])<1e-13)break;
 let t=.5*Math.atan2(2*a[p][q],a[q][q]-a[p][p]),c=Math.cos(t),s=Math.sin(t),app=a[p][p],aqq=a[q][q],apq=a[p][q];
 for(let i=0;i<n;i++)if(i!==p&&i!==q){let x=a[i][p],y=a[i][q];a[i][p]=a[p][i]=c*x-s*y;a[i][q]=a[q][i]=s*x+c*y;}
 a[p][p]=c*c*app-2*s*c*apq+s*s*aqq;a[q][q]=s*s*app+2*s*c*apq+c*c*aqq;a[p][q]=a[q][p]=0;
 for(let i=0;i<n;i++){let x=V[i][p],y=V[i][q];V[i][p]=c*x-s*y;V[i][q]=s*x+c*y;}}
 return {values:a.map((r,i)=>r[i]),vectors:V};}
export function align(A,B){let a=center(A),b=center(B),C=Array.from({length:3},()=>[0,0,0]);b.forEach((p,k)=>p.forEach((x,i)=>a[k].forEach((y,j)=>C[i][j]+=x*y)));
 let [[xx,xy,xz],[yx,yy,yz],[zx,zy,zz]]=C;
 let H=[[xx+yy+zz,yz-zy,zx-xz,xy-yx],[yz-zy,xx-yy-zz,xy+yx,zx+xz],[zx-xz,xy+yx,-xx+yy-zz,yz+zy],[xy-yx,zx+xz,yz+zy,-xx-yy+zz]];
 let e=jacobi(H),k=e.values.indexOf(Math.max(...e.values)),[w,x,y,z]=e.vectors.map(r=>r[k]);
 let R=[[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],[2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]];
 let fitted=b.map(p=>matvec(R,p));return {a,b,fitted,R,rmsd:Math.sqrt(a.reduce((s,p,i)=>s+dot(sub(p,fitted[i]),sub(p,fitted[i])),0)/a.length),raw:Math.sqrt(a.reduce((s,p,i)=>s+dot(sub(p,b[i]),sub(p,b[i])),0)/a.length)};}
export function rotateBetween(p,from,to){let a=unit(from),b=unit(to),v=cross(a,b),s=norm(v),c=Math.max(-1,Math.min(1,dot(a,b)));if(s<1e-10){if(c>0)return p.slice();let ax=unit(cross(a,Math.abs(a[0])<.9?[1,0,0]:[0,1,0]));return sub(mul(ax,2*dot(ax,p)),p);}let axis=mul(v,1/s);return add(add(mul(p,c),mul(cross(axis,p),s)),mul(axis,dot(axis,p)*(1-c)));}
export function randomChain(n,rng=Math.random){let p=[[0,0,0]];for(let i=1;i<n;i++){let z=2*rng()-1,t=2*Math.PI*rng(),r=Math.sqrt(1-z*z);p.push(add(p[i-1],[r*Math.cos(t),r*Math.sin(t),z]));}return p;}
export const rod=n=>Array.from({length:n},(_,i)=>[i,0,0]);
export const fold=n=>{let m=Math.floor((n-1)/2);return Array.from({length:n},(_,i)=>[0,i<=m?i:2*m-i,0]);};
// Move any bead, then project each neighboring bond outward to exactly unit length.
export function moveBead(chain,index,target){let out=chain.map(p=>p.slice());out[index]=target.slice();for(let j=index-1;j>=0;j--)out[j]=add(out[j+1],unit(sub(chain[j],out[j+1])));for(let j=index+1;j<out.length;j++)out[j]=add(out[j-1],unit(sub(chain[j],out[j-1])));return out;}
export function referenceChain(kind,n){if(!Number.isInteger(n)||n<2)throw new Error('At least two beads required');let p;
 if(kind==='helix'){let step=2*Math.PI/3.6,h=.4,r=Math.sqrt(1-h*h)/(2*Math.sin(step/2));p=Array.from({length:n},(_,i)=>[r*Math.cos(i*step),r*Math.sin(i*step),h*i]);}
 else if(kind==='strand'){let dy=.4,dx=Math.sqrt(1-dy*dy);p=Array.from({length:n},(_,i)=>[dx*i,(i%2?1:-1)*dy/2,0]);}
 else if(kind==='arc'){let step=1.8*Math.PI/(n-1),r=1/(2*Math.sin(step/2));p=Array.from({length:n},(_,i)=>[r*Math.cos(i*step),r*Math.sin(i*step),0]);}
 else throw new Error('Unknown reference shape');return center(p);}
export function bestKnown(n){
 if(n===2)return {value:0,kind:'Best known · exact',source:'Two unit bonds align exactly: RMSD = 0'};
 if(n%2===1&&n<=5235)return {value:Math.sqrt((n*n-1)*(5*n*n+3)/(48*n*n)),kind:'Best known · exact',source:'V44 exact maximum for odd N ≤ 5235'};
 const short={4:1.5277777777777778,6:3.6075024715974,8:6.522624070176383,10:10.271828014812819,12:14.85471744194828,14:20.27113097631182,16:26.520991020679044,18:33.60425590170809,20:41.520901400306414};
 if(short[n])return {value:Math.sqrt(short[n]),kind:'Best known · certified',source:'V44 certified short-chain maximum, shown approximately'};
 return knownValues[n]||{value:null,kind:'Best known',source:'No research reference stored for this length'};
}
export function validSavedPair(pair,n){return Array.isArray(pair)&&pair.length===2&&pair.every(c=>Array.isArray(c)&&c.length===n&&c.every(p=>Array.isArray(p)&&p.length===3&&p.every(Number.isFinite))&&c.slice(1).every((p,i)=>Math.abs(norm(sub(p,c[i]))-1)<1e-7));}
