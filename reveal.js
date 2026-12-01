import {rod,fold,center} from './math.js';
// Rounded coordinates from V44 short_exact_results.txt; not a new certificate.
const transverse={"4": [0.666666666667], "6": [0.321831632288, 0.385069388339], "8": [0.196519007548, 0.256668996597, 0.28174098966], "10": [0.131136527578, 0.187981290116, 0.211231233663, 0.225046278565], "12": [0.090771899303, 0.145124248088, 0.166973421652, 0.179792408203, 0.188625185173], "14": [0.0632520367331, 0.115781044831, 0.136581186918, 0.148647571889, 0.156891323225, 0.163057393304], "16": [0.0432109375756, 0.0943947423707, 0.114399984825, 0.125890139762, 0.133680309002, 0.13947207847, 0.144036684553], "18": [0.027912131209, 0.0780898035121, 0.0974820643412, 0.108522635307, 0.115956688533, 0.121453413605, 0.125766129894, 0.129290610507], "20": [0.0158125581029, 0.0652286655951, 0.0841403135548, 0.094823749594, 0.101972980585, 0.107232726435, 0.111342532662, 0.114689618072, 0.117498836804]};
export function referencePair(n){
 if(n===2)return [center(rod(n)),center(rod(n))];
 if(n%2)return [center(rod(n)),center(fold(n))];
 let m=n/2,b=transverse[n].slice(),weights=b.map((_,i)=>m*m-(i+1)**2);
 // Restore the zero moment after rounding the supplied algebraic root.
 let correction=(m*m/2-weights.reduce((s,w,i)=>s+w*b[i],0))/weights.reduce((s,w)=>s+w,0);
 b=b.map(x=>x+correction);let a=b.map(x=>Math.sqrt(1-x*x));
 let v=[...a.slice().reverse().map(x=>-x),0,...a],w=[...b.slice().reverse(),-1,...b],p=[[0,0,0]];
 for(let j=0;j<v.length;j++)p.push([p[j][0]+v[j],p[j][1]+w[j],0]);
 return [center(rod(n)),center(p)];
}
