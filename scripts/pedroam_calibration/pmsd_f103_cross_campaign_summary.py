"""Re-difference published, matched S7 groups. No evaluation cases are regenerated."""
import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

FILES={'p03':'F94_p03_native_position.json','tampere':'F95_tampere_native_position.json',
       'uliss':'F102_uliss_native_position.json','magnitude':'F99_mirrored_magnitude.json',
       'signed_intervals':'F55_paired_pattern.json','endpoint_intervals':'F67_endpoint_interval.json',
       'endpoint_knn':'F68_endpoint_knn.json'}


def arch_rows(point):
    groups=defaultdict(dict)
    for walk,seed,arch,recipe,arm,err in point:
        if arm in ('earlier','later'):
            g=groups[walk,seed,arch]
            assert (recipe,arm) not in g
            g[recipe,arm]=err
    out=[]
    for (walk,seed,arch),rr in groups.items():
        a=rr['continuous_only','earlier']-rr['continuous_only','later']
        b=rr['three_arm','earlier']-rr['three_arm','later']
        out.append(dict(walk=walk,seed=seed,architecture=arch,continuous_earlier_minus_later_m=a,
                        three_arm_earlier_minus_later_m=b,recipe_difference_m=b-a))
    return out


def aggregate(rows):
    out={}
    for arch in ('bigru','transformer'):
        a=[r for r in rows if r['architecture']==arch]
        v=[r['recipe_difference_m'] for r in a]
        out[arch]=dict(paired_groups=len(a),toward_earlier_under_three_arm=sum(x< -1e-12 for x in v),
            three_arm_earlier_absolute_winner=sum(r['three_arm_earlier_minus_later_m']< -1e-12 for r in a),
            mean_interaction_m=mean(v),median_interaction_m=median(v),
            min_max_interaction_m=[min(v),max(v)])
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('published',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    raw={k:(a.published/n).read_bytes() for k,n in FILES.items()}
    d={k:json.loads(v) for k,v in raw.items()}
    x=d['p03']
    fits=[('P03',r['seed'],r['arch'],r['recipe'],r['arm'],r['point_mae_m']) for r in x['neural_fits']]
    baseline={'P03':(x['windows'],x['baselines_mae_m']['endpoints'],x['baselines_mae_m']['retained_position_native_times'])}
    observed_means={('P03',r,m):z['point_mae_m'] for r,q in x['neural_recipe_means'].items() for m,z in q.items()}
    y=d['tampere']
    for n,r in y['controls'].items():
        baseline[n]=(r['windows'],r['mae_m']['endpoints'],r['mae_m']['retained_position_native_times'])
    for line in y['fit_rows']:
        z=dict(zip(y['fit_columns'],line,strict=True))
        fits.append((z['panel'],z['seed'],z['arch'],z['recipe'],z['arm'],z['point_mae_m']))
    observed_means.update({(z['panel'],z['recipe'],z['arm']):z['point_mae_m'] for z in y['summary']})
    u=d['uliss']
    for n,r in u['baselines'].items():
        baseline[n]=(r['windows'],r['mae_m']['endpoints'],r['mae_m']['retained_native_times'])
    for line in u['fit_rows']:
        z=dict(zip(u['fit_columns'],line,strict=True))
        fits.append((z['walk'],z['seed'],z['arch'],z['recipe'],z['arm'],z['mae']))
    for line in u['summary']:
        z=dict(zip(u['summary_columns'],line,strict=True))
        observed_means[z['walk'],z['recipe'],z['arm']]=z['mae']
    assert len(fits)==7*12*3 and sum(v[0] for v in baseline.values())==79
    g=defaultdict(list)
    for n,s,arch,rec,arm,e in fits:
        g[n,rec,arm].append(e)
    means={k:mean(v) for k,v in g.items()}
    assert len(means)==42 and all(len(v)==6 for v in g.values())
    assert set(means)==set(observed_means)
    assert max(abs(v-observed_means[k]) for k,v in means.items())<1e-12
    points=[]
    for n,(N,ep,native) in baseline.items():
        rm={f'{r}/{arm}':z for (walk,r,arm),z in means.items() if walk==n}
        points.append({'walk':n,'windows':N,'endpoint_mae_m':ep,'retained_native_mae_m':native,
                      'recipe_arm_mae_m':rm,
                      'means_better_than_both':sum(z<min(ep,native) for z in rm.values()),
                      'fit_arms_better_than_both':sum(z<min(ep,native) for w,*_,z in fits if w==n)})
    effects=arch_rows(fits)
    assert len(effects)==42
    f=d['magnitude']
    smaller=[]
    for row in f['fit_point_rows']:
        z=dict(zip(f['fit_point_columns'],row,strict=True))
        if z['support_group']!='same_magnitude':
            continue
        n=f"{z['panel']}/{z['magnitude_s']}"
        for arm in ('earlier','later'):
            smaller.append((n,z['seed'],z['arch'],z['recipe'],arm,z[f'{arm}_minus_sync_m']))
    matched_size=arch_rows(smaller)
    assert len(matched_size)==96
    old_intervals=d['signed_intervals']['matched_pairs_by_pad']
    endpoint={}
    for n in ('P03','ULISS_S2'):
        c=d['endpoint_intervals']['panels'][n]
        p=d['endpoint_knn']['panels'][n]
        assert c['windows']==p['windows']
        assert p['f67_same_support']==c['probabilistic']
        endpoint[n]={"windows":c['windows'],"s1_p04":c['probabilistic']['s1_p04'],"source_only_knn":p['knn']}
    out=dict(input_sha256={FILES[k]:hashlib.sha256(b).hexdigest() for k,b in raw.items()},
             point_baselines=points,training_recipe_interaction_all_offsets=aggregate(effects),
             training_recipe_interaction_fixed_magnitude=aggregate(matched_size),
             paired_interactions=effects,paired_fixed_magnitude_interactions=matched_size,
             separate_signed_coverage_evidence=old_intervals,separate_probability_controls=endpoint)
    a.out.write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
