// F21: fixed shrinkage grid vs F20 on identical synthetic draws.
function run(){
  const seed=2026120420,reps=80,tests=4000,N=[8,16,32,64,128,256,512];
  let state=seed,extra=null;
  function rnd(){state^=state<<13;state^=state>>>17;state^=state<<5;return ((state>>>0)+.5)/4294967296;}
  function gauss(){if(extra!==null){const v=extra;extra=null;return v;}
    const m=Math.sqrt(-2*Math.log(rnd())),a=2*Math.PI*rnd();extra=m*Math.sin(a);return m*Math.cos(a);}
  const keys=["sync","earlier","later"],bounds=[[7,16],[5,14],[9,18]],d=Array.from({length:22},(_,i)=>i+1);
  const kept=bounds.map(([a,b])=>d.filter(j=>j<a||j>b));if(kept.some(k=>k.length!==12||k.includes(12)))throw Error("mask");
  function draw(n){return Array.from({length:n},()=>{
    const a=gauss(),b=[0,...d.map(gauss)],e=gauss(),common=.4*a+.8*e,r=.6/Math.sqrt(2);
    return {x:kept.map(k=>[1,a,...k.map(j=>b[j])]), y:[common+r*(b[7]+b[8]),common+r*(b[15]+b[16]),common+.3*(b[5]+b[6]+b[17]+b[18])],
      oracle:[[.4*a,.4*a,.4*a+r*(b[7]+b[8])],[.4*a,.4*a+r*(b[15]+b[16]),.4*a],[.4*a+.3*(b[5]+b[6]+b[17]+b[18]),.4*a+.3*(b[17]+b[18]),.4*a+.3*(b[5]+b[6])]]};
  });}
  function pred(a,b){let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s;}
  function fit(data,world,k,anchor,ridge){
    const q=data[0].x[k].length,M=Array.from({length:q},(_,i)=>Array.from({length:q+1},(_,j)=>j===i?ridge:(j===q&&anchor?ridge*anchor[i]:0)));
    for(const r of data){const x=r.x[k],y=r.y[world];for(let i=0;i<q;i++){for(let j=0;j<q;j++)M[i][j]+=x[i]*x[j];M[i][q]+=x[i]*y;}}
    for(let i=0;i<q;i++){const p=M[i][i];if(Math.abs(p)<1e-13)throw Error("singular fit");for(let j=i;j<=q;j++)M[i][j]/=p;for(let z=0;z<q;z++)if(z!==i){const v=M[z][i];for(let j=i;j<=q;j++)M[z][j]-=v*M[i][j];}}
    return M.map(v=>v[q]);
  }
  function rad(data,w,k,b){const m=Math.ceil(.90*(data.length+1));if(m>data.length)return null;const v=data.map(r=>Math.abs(r.y[w]-pred(b,r.x[k]))).sort((a,b)=>a-b);return v[m-1];}
  function scores(errors,h){let c=0,s=0;for(const e of errors){c+=e<=h;s+=2*h+20*Math.max(0,e-h);}return [c/errors.length,s/errors.length,2*h];}
  const calNames=["zero-label source","target radius only"], penalties=[1,8,32,128], out={};
  const train=draw(4000),sourceCal=draw(2500);
  const source=keys.map((_,k)=>fit(train,0,k,null,0)), sh=source.map((b,k)=>rad(sourceCal,0,k,b));
  const z90=1.6448536269514722,vars=[[1,1,.64],[1,.64,1],[.64,.82,.82]];
  const by={},add=(w,n,m,val)=>{(by[[w,n,m]]??=[]).push(val)};
  for(let rep=0;rep<reps;rep++){
    const target=draw(512), test=draw(tests);
    for(const w of [1,2]){
      const oldErr=source.map((b,k)=>test.map(r=>Math.abs(r.y[w]-pred(b,r.x[k]))));
      const oracle=keys.map((_,k)=>scores(test.map(r=>Math.abs(r.y[w]-r.oracle[w][k])),z90*Math.sqrt(vars[w][k])));
      const benchmark=oracle.reduce((s,r)=>s+r[1],0)/3;
      function put(n,method,arr){
        if(arr.some(x=>x===null)){add(w,n,method,null);return;}
        const c=arr.map(x=>x[0]),avg=arr.reduce((s,x)=>s+x[1],0)/3;
        add(w,n,method,{coverage:c,arm_score:arr.map(x=>x[1]),mean_score_ratio:avg/benchmark,worst_coverage:Math.min(...c),width:arr.map(x=>x[2])});
      }
      put(0,"world-aware oracle",oracle);
      put(0,calNames[0],oldErr.map((e,k)=>scores(e,sh[k])));
      for(const count of N){
        const labelled=target.slice(0,count),half=count/2;
        put(count,calNames[1],source.map((b,k)=>{const h=rad(labelled,w,k,b);return h===null?null:scores(oldErr[k],h);}));
        if (Math.ceil(.90*(half+1))>half) {
          for (const ridge of penalties) add(w,count,"ridge "+ridge,null);
          continue;
        }
        // Penalize movement toward the source fit equally for all coefficients, including intercept.
        for (const ridge of penalties) put(count,"ridge "+ridge,source.map((b,k)=>{
          const tuned=fit(labelled.slice(0,half),w,k,b,ridge);
          const h=rad(labelled.slice(half),w,k,tuned);
          return scores(test.map(r=>Math.abs(r.y[w]-pred(tuned,r.x[k]))),h);
        }));
      }
    }
  }
  const avg=a=>a.reduce((x,y)=>x+y,0)/a.length;
  const quant=(a,p)=>a.slice().sort((a,b)=>a-b)[Math.floor(p*(a.length-1))];
  for(const [code,r] of Object.entries(by)){
    const [w,n,m]=code.split(","),v=r.filter(x=>x!==null),h=(out[w]??={})[n]??={};h[m]={reps:v.length};
    if(!v.length)continue;
    Object.assign(h[m],{mean_coverage_by_arm:keys.map((_,k)=>avg(v.map(x=>x.coverage[k]))),
      mean_interval_width_by_arm:keys.map((_,k)=>avg(v.map(x=>x.width[k]))),
      worst_arm_coverage_p10_p50_p90:[.1,.5,.9].map(p=>quant(v.map(x=>x.worst_coverage),p)),
      mean_proper_score_ratio_to_oracle:avg(v.map(x=>x.mean_score_ratio)),
      fraction_reps_illustrative_88pct_all_arms_and_1p1_mean_oracle_score:avg(v.map(x=>Number(x.worst_coverage>=.88&&x.mean_score_ratio<=1.1)))});
  }
  const paired={};
  const pass=x=>x.worst_coverage>=.88&&x.mean_score_ratio<=1.1;
  for(const w of [1,2]) for(const n of N){
    const baseline=by[[w,n,"ridge 1"]];
    if(!baseline[0])continue;
    for(const method of ["target radius only",...penalties.slice(1).map(x=>"ridge "+x)]){
      const trial=by[[w,n,method]];
      if(trial.length!==baseline.length||trial.some(x=>!x))throw Error("pairing");
      const diff=trial.map((x,i)=>x.mean_score_ratio-baseline[i].mean_score_ratio);
      ((paired[w]??={})[n]??={})[method]={
        mean_score_ratio_delta_vs_ridge1:avg(diff),
        wins_on_proper_score:diff.filter(x=>x<0).length,
        joint_pass_added:trial.filter((x,i)=>pass(x)&&!pass(baseline[i])).length,
        joint_pass_lost:trial.filter((x,i)=>!pass(x)&&pass(baseline[i])).length
      };
    }
  }
  return {scope:"F21 synthetic stress on exactly the F20 draws; no field evidence or tuning claim",
    ridge_penalties:penalties,paired_contrasts:paired,
    seed,reps,tests_per_rep:tests,train_source:4000,cal_source:2500,arm_order:keys,
    world_labels:{"1":"earlier-restores","2":"both-remove"},label_budgets:N,results:out};
}
console.log(JSON.stringify(run(),null,2));
