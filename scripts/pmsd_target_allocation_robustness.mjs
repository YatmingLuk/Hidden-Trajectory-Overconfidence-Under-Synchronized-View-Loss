// F23: fixed F22 candidates tested on new seeds and coupling magnitudes.
import {run} from "./pmsd_target_label_allocation.mjs";
const seeds=[2026120423,2026120424],magnitudes=[.5,1,1.5];
const runs=[];
for(const seed of seeds)for(const g of magnitudes){const r=run(seed,g);runs.push({seed,coupling:g,results:r.results,paired_contrasts:r.paired_contrasts});}
const header={scope:"Synthetic robustness, fixed candidate set, no field data",seeds,magnitudes,reps_per_cell:80};
if(process.argv.includes("--compact")){
  const metrics=["mean_proper_score_ratio_to_oracle","fraction_reps_illustrative_88pct_all_arms_and_1p1_mean_oracle_score","worst_arm_coverage_p10_p50_p90","mean_coverage_by_arm","mean_interval_width_by_arm"];
  const rows=runs.flatMap(r=>Object.entries(r.results).flatMap(([world,byBudget])=>Object.entries(byBudget).filter(([n])=>+n>=64).flatMap(([n,methods])=>Object.entries(methods).map(([m,x])=>[r.seed,r.coupling,+world,+n,m,...metrics.map(k=>x[k])]))));
  console.log(JSON.stringify({...header,columns:["seed","coupling","world","labels","method",...metrics],rows}));
}else console.log(JSON.stringify({...header,runs},null,2));
