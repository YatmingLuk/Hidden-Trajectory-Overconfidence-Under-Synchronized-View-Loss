import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
export function summarize(a,b) {
  const q = new Map();
  const key = (...x) => JSON.stringify(x);
  const eq=(x,y)=>Math.abs(x-y)<1e-10;
  const need=(x,m)=>{if(!x) throw new Error(m);};
  const panels08={oneplus_nord2:7,pixel7:7,samsung_a52:8};
  need(eq(a.radius_m,b.retained_radius_m),"width");
  const width=2*a.radius_m;
  function put(n,p,r,h,v,count){
    const id=key(n,p,r);
    if(!q.has(id))q.set(id,{n,p,r,count,arms:{}});
    const z=q.get(id);
    need(z.count===count && !(h in z.arms),"duplicate/denominator");
    need(eq(v[1],width),"common width mismatch");
    z.arms[h]=v;
  }
  for(const [p,c,r,h,v] of a.aggregate_rows)
    if(c==="neural_median")put("F108",p,r,h,v,panels08[p]);
  for(const [p,r,h,_,v] of b.aggregate_rows)
    put("F109",p,r,h,v,b.simple[p].n);
  const fit=new Map();
  function row(n,p,seed,arch,r,h,m) {
    const id=key(n,p,r,h);
    if(!fit.has(id))fit.set(id,new Map());
    const g=fit.get(id), f=key(seed,arch);
    need(!g.has(f),"duplicate fit");
    g.set(f,m);
  }
  for(const [p,s,A,r,h,c,m] of a.fit_rows)if(c==="neural_median")row("F108",p,s,A,r,h,m);
  for(const [p,s,A,r,h,_,m] of b.fit_rows)row("F109",p,s,A,r,h,m);
  const out=[];
  for(const {n,p,r,count,arms} of q.values()){
    need(Object.keys(arms).length===3 && Number.isInteger(count),"arm groups");
    const g=fit.get(key(n,p,r,"sync"));
    for(const [h,v] of Object.entries(arms)){
      const rows=fit.get(key(n,p,r,h));
      need(rows.size===6 && [...g.keys()].every(k=>rows.has(k)),"fit pairing");
      for(let i=0;i<4;i++)
        need(eq([...rows.values()].reduce((s,m)=>s+m[i],0)/6,v[i]),"fit mean mismatch");
    }
    const full=Object.values(arms).every(v=>v[0]===1);
    for(const side of ["earlier","later"]){
      const x=arms.sync,y=arms[side];
      out.push({source:n,panel:p,recipe:r,shift:side,window_device_rows:count,
        fit_count:6,width_m:width,all_three_arms_full_coverage:full,
        sync_coverage:x[0],shifted_coverage:y[0],
        sync_mae_m:x[2],shifted_mae_m:y[2],
        sync_interval_score_m:x[3],shifted_interval_score_m:y[3],
        delta_coverage_pp:100*(x[0]-y[0]),delta_mae_m:x[2]-y[2],
        delta_interval_score_m:x[3]-y[3]});
    }
  }
  need(out.length===28,"missing panel/recipe directions");
  return out;
}

const inputs=[
  "c5c8f599d83cbd2ed118d8613d8e824054f4d312",
  "2599555eb4b6cd4ac75f4387fca4b14ddbf8f773",
];
const files=process.argv.slice(2);
if(files.length!==2) throw new Error("usage: script F108.json F109.json");
const data=files.map((f,i)=>{
  const b=readFileSync(f);
  const h=createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");
  if(h!==inputs[i])throw new Error("unexpected aggregate file digest: "+f);
  return JSON.parse(b);
});
const rows=summarize(...data);
process.stdout.write([Object.keys(rows[0]).join(","), ...rows.map(x=>Object.values(x).join(","))].join("\n")+"\n");
