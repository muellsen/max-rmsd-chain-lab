const copy=p=>p.map(c=>c.map(x=>x.slice()));
// A move is one bead drag or a shape-changing button action, never a camera orbit.
export class RecordHistory{
 constructor(saved=null){this.move=saved?.move??0;this.best=saved?.best??-Infinity;this.points=saved?.points?.map(p=>({...p}))??[];this.records=saved?.records?.map(r=>({...r,pair:copy(r.pair)}))??[];}
 beginMove(){this.move++;}
 observe(score,pair,progress=null){if(!Number.isFinite(score))throw new Error('Invalid RMSD');let improved=score>this.best+1e-10;if(improved){this.best=score;let record={move:this.move,score,pair:copy(pair)};if(this.records.at(-1)?.move===this.move)this.records[this.records.length-1]=record;else this.records.push(record);this.records=this.records.slice(-12);}
 let position=progress===null?this.move:Math.max(0,this.move-1+Math.min(.999,Math.max(0,progress)));let point={move:position,score};if(this.points.at(-1)?.move===position&&this.points.at(-1)?.score===score){}else this.points.push(point);if(this.points.length>2000)this.points=[this.points[0],...this.points.slice(-1999)];return improved;}
 serialize(){return {move:this.move,best:this.best,points:this.points,records:this.records};}
}
