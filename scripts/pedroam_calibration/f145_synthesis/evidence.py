"""Reassemble existing published aggregates. No model, sensor or target reads."""
import argparse, hashlib, json
from pathlib import Path

def read(root,name):
    raw=(root/name).read_bytes()
    return json.loads(raw),hashlib.sha256(raw).hexdigest()

def assemble(root):
    forest,hf=read(root,'F134_pilotA.json'); held,hh=read(root,'F135_handheld.json')
    bb,hb=read(root,'F122_scores.json')
    a={}
    for ident,source in [('F134',forest['score']),('F135',held['primary'])]:
        a[ident]={}
        for sign in ('-1','1'):
            group=source[f'{sign}/all']
            ctx=[source[f'{sign}/{k}']['n'] for k in (0,1)]
            if sum(ctx)!=group['n']:raise ValueError('context denominator mismatch')
            r=group['forecasts']['revisions'];row={}
            for metric in ('brier','log_score'):
                coarse,sync,shifted=r[metric]
                baselines=[group['forecasts'][b][metric] for b in ('prevalence','endpoint_speed')]
                assert all(len(set(vals))==1 for vals in baselines)
                row[metric]=dict(coarse=coarse,sync_rich=sync,offset_rich=shifted,
                     source_prevalence=baselines[0][0],endpoint_speed=baselines[1][0],
                     rich_minus_coarse=[sync-coarse,shifted-coarse],
                     rich_minus_prevalence=[sync-baselines[0][0],shifted-baselines[0][0]])
            row.update(n_same_windows=group['n'],low_high=ctx,
                       signed_rich_minus_coarse_probability_pp={
                          k:[100*v for v in source[f'{sign}/{k}']['forecasts']['revisions']['revisions']]
                          for k in ('0','1','all')})
            a[ident][sign]=row
    z=bb['primary'];c=z['scores']['source_budget_constant'];q=z['scores']['quality_matched_budget']
    assert c['n']==q['n']==z['n'] and abs(q['width']-c['width'])<1e-12 and q['MAE']==c['MAE']
    d={k:q[k]-c[k] for k in ('coverage','width','interval_score','outside_penalty','MAE')}
    assert abs(z['matched_minus_constant']['interval_score']-d['interval_score'])<1e-12
    return dict(aggregate_sha256={'F134':hf,'F135':hh,'F122':hb},Pilot_A=a,
                Pilot_B={'F122':dict(n=z['n'],constant=c,quality_same_budget=q,
                   constant_covered=round(c['coverage']*c['n']),quality_covered=round(q['coverage']*q['n']),
                   quality_minus_constant=d,raw_quality=z['scores']['quality_raw'])},
                scope='three previously scored comparisons; reuse their original denominators; no new outcomes')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('inputs',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(assemble(a.inputs),sort_keys=True,indent=2)+'\n')
