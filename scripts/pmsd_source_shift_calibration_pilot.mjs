// Reproducible single-seed synthetic feasibility run; no dependencies.
function run(){
let state=20261204;
const uniform=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return (state+.5)/4294967296};
let spare=null;
const n=()=>{if(spare!==null){const z=spare;spare=null;return z;}const m=Math.sqrt(-2*Math.log(uniform())),a=2*Math.PI*uniform();spare=m*Math.sin(a);return m*Math.cos(a)};
const domain=Array.from({length:22},(_,i)=>i+1), keys=["sync","earlier","later"], masks={sync:[7,16],earlier:[5,14],later:[9,18]};
const keep=Object.fromEntries(keys.map(k=>[k,domain.filter(j=>j<masks[k][0]||j>masks[k][1])]));
if(Object.values(keep).some(s=>s.length!==12||s.includes(12)))throw Error("mask");
const gen=(size)=>Array.from({length:size},()=>{const a=n(),b=[null,...domain.map(n)],e=n(),base=.4*a+.8*e;return {a,b,ys:[base+(.6/Math.sqrt(2))*(b[7]+b[8]),base+(.6/Math.sqrt(2))*(b[15]+b[16]),base+.3*(b[5]+b[6]+b[17]+b[18])]}});
const x=(r,k)=>[1,r.a,...keep[k].map(j=>r.b[j])], dot=(a,b)=>a.reduce((v,y,i)=>v+y*b[i],0);
function fit(k,data){const dim=x(data[0],k).length;let M=Array.from({length:dim},()=>new Array(dim+1).fill(0));
for(const r of data){const v=x(r,k);for(let i=0;i<dim;i++){for(let j=0;j<dim;j++)M[i][j]+=v[i]*v[j];M[i][dim]+=v[i]*r.ys[0]}}
for(let i=0;i<dim;i++){const piv=M[i][i];for(let j=i;j<=dim;j++)M[i][j]/=piv;for(let k=0;k<dim;k++)if(k!==i){const p=M[k][i];for(let j=i;j<=dim;j++)M[k][j]-=p*M[i][j]}}
return M.map(v=>v[dim]);}
const train=gen(4000), cal=gen(2500),test=gen(20000),q=xs=>xs.sort((a,b)=>a-b)[Math.ceil(.9*(xs.length+1))-1];
const models=Object.fromEntries(keys.map(k=>[k,fit(k,train)])),pred=(r,k)=>dot(models[k],x(r,k));
const abs=Object.fromEntries(keys.map(k=>[k,cal.map(r=>Math.abs(r.ys[0]-pred(r,k)))]));
const rp=q(keys.flatMap(k=>abs[k])),rs=Object.fromEntries(keys.map(k=>[k,q(abs[k])]));
const z=1.6448536269514722;
const goodCenters=[(r,k)=>.4*r.a+(k==="later"?.6/Math.sqrt(2)*(r.b[7]+r.b[8]):0),(r,k)=>.4*r.a+(k==="earlier"?.6/Math.sqrt(2)*(r.b[15]+r.b[16]):0),(r,k)=>.4*r.a+.3*((k==="sync"||k==="later"?r.b[5]+r.b[6]:0)+(k==="sync"||k==="earlier"?r.b[17]+r.b[18]:0))];
const oracleVar=[[1,1,.64],[1,.64,1],[.64,.82,.82]];
const results={};
for(let w=0;w<3;w++){results[w]={};for(const [i,k] of keys.entries()){const group={};for(const [name,center,radius] of [["learned_pooled",r=>pred(r,k),rp],["learned_by_mask",r=>pred(r,k),rs[k]],["oracle",r=>goodCenters[w](r,k),z*Math.sqrt(oracleVar[w][i])]]){let c=0,e=0,s=0;for(const r of test){const a=Math.abs(center(r)-r.ys[w]);c+=a<=radius;e+=a;s+=2*radius+20*Math.max(0,a-radius);}group[name]={coverage:c/test.length,MAE:e/test.length,width:2*radius,interval_score:s/test.length}}
results[w][k]=group}}
return {scope:"Synthetic pilot with one source regime; exploratory not field",train:train.length,calibration:cal.length,test_per_regime:test.length,source:"later-restores",target_regimes:["later-restores","earlier-restores","both-remove"],paired_test_observations_identical_across_regimes:true,results};
}
console.log(JSON.stringify(run(), null, 2));
